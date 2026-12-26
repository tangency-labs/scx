// Written for solidcorex. Apache-2.0.
//! Drawings are done (research 74 §55, HL6): the named list of parts drawn with no
//! `uncertain` span, and the primitives, a plate, a cut ball, a wire and many placed bodies
//! against closed-form truth (the cylinder's generators at plus and minus its radius, a
//! sphere's circle of its own radius, the hidden length behind an occluder, every hole of a
//! plate hiding the same part of its bottom circle). Nothing is read from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::many_single_char_names,
    clippy::cast_precision_loss
)]

mod common;

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use common::{
    Report, at, draw, draw_with, hidden_length, merged, mm, p, point, settings_with, unit, v, view,
    visible_length,
};
use scx_bodyq::{PointClass, classify_point};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::{Brep, Document, EdgeShape, RegionId, UvSide};
use scx_curve::{Circle, Curve};
use scx_hlr::{Cover, Drawing, DrawnLine, SilhouetteCurve, Source, View, Visibility};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Inversion;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Extrusion, Offset, Procedural, Surface};
use scx_testkit::bodies::made::{self, Hole};

/// How far a span's length may lie from its closed form, in mm of arc: each of its two ends is
/// a cut certified to the resolution (1e-5 mm). The worst seen over the plate's tilts and the
/// cut ball's 60 views is 5.0e-6 (research 74 §55b; it was 1.9e-4 before HL7 narrowed a meet's
/// bracket near a conic piece's end).
const CUT_ERROR: f64 = 2e-5;

// ---- truth helpers -------------------------------------------------------------------------

/// A sample of `n` directions spread over the sphere (a golden-angle spiral).
fn spread(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|k| {
            let z = 1.0 - 2.0 * (k as f64 + 0.5) / n as f64;
            let r = (1.0 - z * z).sqrt();
            let a = k as f64 * PI * (3.0 - 5.0_f64.sqrt());
            v(r * fmath::cos(a), r * fmath::sin(a), z)
        })
        .collect()
}

/// The parameters of the ray from `q` towards the eye (along `-sight`) inside the closed box
/// `[lo, hi]`, as `(entry, exit)`; `None` when it misses.
fn box_span(q: Point3, sight: Vec3, lo: [f64; 3], hi: [f64; 3]) -> Option<(f64, f64)> {
    let (qa, da) = ([q.x, q.y, q.z], [-sight.x, -sight.y, -sight.z]);
    let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
    for k in 0..3 {
        if da[k].abs() < 1e-300 {
            if qa[k] < lo[k] - 1e-9 || qa[k] > hi[k] + 1e-9 {
                return None;
            }
            continue;
        }
        let (a, b) = ((lo[k] - qa[k]) / da[k], (hi[k] - qa[k]) / da[k]);
        s0 = s0.max(a.min(b));
        s1 = s1.min(a.max(b));
    }
    (s1 - s0 > -1e-9).then_some((s0, s1))
}

/// Whether the ray from `q` towards the eye enters the box beyond `q`.
fn box_hides(q: Point3, sight: Vec3, lo: [f64; 3], hi: [f64; 3]) -> bool {
    box_span(q, sight, lo, hi).is_some_and(|(s0, s1)| s1 > 1e-7 && s1 - s0 > -1e-9)
}

/// The span of the ray inside the ball of radius `r` about `c`.
fn ball_span(q: Point3, sight: Vec3, c: Point3, r: f64) -> Option<(f64, f64)> {
    let d = -sight;
    let o = q - c;
    let (b, cc) = (o.dot(d), o.dot(o) - r * r);
    let disc = b * b - cc;
    (disc > 0.0).then(|| (-b - disc.sqrt(), -b + disc.sqrt()))
}

/// Whether the ray from `q` towards the eye enters the ball about the origin of radius `r`
/// without the part beyond the plane `y = cut`.
fn cut_ball_hides(q: Point3, sight: Vec3, r: f64, cut: f64) -> bool {
    let Some((s0, s1)) = ball_span(q, sight, p(0.0, 0.0, 0.0), r) else {
        return false;
    };
    // y(s) = q.y - sight.y s <= cut
    let dy = -sight.y;
    let (h0, h1) = if dy.abs() < 1e-300 {
        if q.y <= cut {
            (f64::NEG_INFINITY, f64::INFINITY)
        } else {
            return false;
        }
    } else {
        let s = (cut - q.y) / dy;
        if dy > 0.0 {
            (f64::NEG_INFINITY, s)
        } else {
            (s, f64::INFINITY)
        }
    };
    let (a, b) = (s0.max(h0), s1.min(h1));
    b > 1e-7 && b - a > 1e-7
}

/// Every span of every line is decided (no `uncertain`, no pending) and agrees with `hides`
/// at nine points inside it.
fn agrees(bodies: &[(&Brep, Frame)], d: &Drawing, sight: Vec3, hides: impl Fn(Point3) -> bool) {
    agrees_except(bodies, d, sight, |_| false, hides);
}

/// As [`agrees`], leaving out the points `skip` names (those on a surface the closed form
/// cannot place a ray against without a tolerance, which another test judges).
fn agrees_except(
    bodies: &[(&Brep, Frame)],
    d: &Drawing,
    sight: Vec3,
    skip: impl Fn(Point3) -> bool,
    hides: impl Fn(Point3) -> bool,
) {
    assert_eq!(d.exhausted, None);
    for line in &d.lines {
        // adjacent spans of one visibility as one, whatever their covers: the points are
        // spread over each run of the visibility, as before spans carried covers
        let mut runs: Vec<(f64, f64, Visibility)> = Vec::new();
        for s in &line.spans {
            match runs.last_mut() {
                Some(last) if last.2 == s.visibility && last.1 == s.t.min() => last.1 = s.t.max(),
                _ => runs.push((s.t.min(), s.t.max(), s.visibility)),
            }
        }
        for (lo, hi, visibility) in runs {
            for k in 1..10 {
                let t = lo + (hi - lo) * f64::from(k) / 10.0;
                let q = point(bodies, line, t);
                if skip(q) {
                    continue;
                }
                let want = hides(q);
                match visibility {
                    Visibility::Visible => assert!(
                        !want,
                        "{sight:?}: {:?} at {t} ({q:?}) is hidden: {line:?}",
                        line.source
                    ),
                    Visibility::Hidden { .. } => assert!(
                        want,
                        "{sight:?}: {:?} at {t} ({q:?}) is seen: {line:?}",
                        line.source
                    ),
                    other => panic!("{:?}: {other:?}", line.source),
                }
            }
        }
    }
}

fn silhouettes(d: &Drawing) -> Vec<&DrawnLine> {
    d.lines
        .iter()
        .filter(|l| matches!(l.source, Source::Silhouette { .. }))
        .collect()
}

fn edge_circles<'a>(
    bodies: &[(&Brep, Frame)],
    d: &'a Drawing,
    body: usize,
) -> Vec<(&'a DrawnLine, Circle)> {
    d.lines
        .iter()
        .filter(|l| l.body == body)
        .filter_map(|l| {
            let Source::Edge(e) = &l.source else {
                return None;
            };
            match bodies[body].0.edge(*e).unwrap().shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some((l, *c)),
                _ => None,
            }
        })
        .collect()
}

// ---- a sphere -------------------------------------------------------------------------------

/// A sphere seen from any direction has the great circle of its own radius about its own
/// centre, in the plane across the view, seen whole.
#[test]
fn a_sphere_from_any_direction_has_a_circle_silhouette_of_its_radius() {
    let doc = Document::default();
    let r = 2.5;
    let s = made::sphere(&Frame::WORLD, mm(r), &doc).unwrap().body;
    // Placed away from the origin and turned, so the answer is in the world's coordinates.
    let place = Frame::new(p(3.0, -2.0, 1.5), v(0.2, 0.3, 1.0), v(1.0, -0.1, 0.0)).unwrap();
    let centre = p(3.0, -2.0, 1.5);
    let bodies = [(&s, place)];
    for dir in spread(60) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        let outlines = silhouettes(&d);
        assert_eq!(outlines.len(), 1, "{sight:?}: {d:#?}");
        let line = outlines[0];
        assert_eq!(line.spans.len(), 1, "{sight:?}");
        assert_eq!(line.spans[0].visibility, Visibility::Visible, "{sight:?}");
        let Source::Silhouette {
            curve: SilhouetteCurve::Circle(c),
            ..
        } = &line.source
        else {
            panic!("a circle: {line:?}")
        };
        assert!((c.radius().mm() - r).abs() < 1e-12, "{sight:?}: {c:?}");
        // Drawn whole.
        assert!((line.spans[0].t.length() - TAU).abs() < 1e-12, "{sight:?}");
        for k in 0..12 {
            let q = point(&bodies, line, TAU * f64::from(k) / 12.0 + 0.1);
            let rel = q - centre;
            assert!((rel.length() - r).abs() < 1e-12, "{sight:?}: {q:?}");
            assert!(rel.dot(sight).abs() < 1e-12, "{sight:?}: {q:?}");
        }
        // The circle only grazes the ball: the ray towards the eye has no length inside it.
        agrees(&bodies, &d, sight, |q| {
            ball_span(q, sight, centre, r).is_some_and(|(s0, s1)| s1 > 1e-7 && s1 - s0 > 1e-6)
        });
    }
}

// ---- a cylinder -----------------------------------------------------------------------------

/// A cylinder's two generators lie at plus and minus its radius from the projected axis, are
/// seen in their whole height, and the caps' rims are half hidden or seen as the tilt says.
#[test]
fn a_cylinder_has_its_generators_at_plus_and_minus_r_from_the_axis() {
    let doc = Document::default();
    let (r, h) = (2.0, 5.0);
    let c = made::cylinder(&Frame::WORLD, mm(r), mm(h), &doc)
        .unwrap()
        .body;
    let place = Frame::new(p(-1.0, 4.0, 2.0), v(0.1, 0.2, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    let bodies = [(&c, place)];
    let axis = *place.z();
    let mut seen = 0;
    for dir in spread(60) {
        let sight = unit(dir);
        // Along the axis a cylinder has no generators (the existing end-on test).
        if sight.dot(axis).abs() > 0.98 {
            continue;
        }
        let d = draw(&bodies, &view(dir));
        let lines: Vec<&DrawnLine> = silhouettes(&d)
            .into_iter()
            .filter(|l| {
                matches!(
                    l.source,
                    Source::Silhouette {
                        curve: SilhouetteCurve::Line(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(lines.len(), 2, "{sight:?}: {d:#?}");
        // The offsets from the axis across the view: one each side, each of length r.
        let across = unit(sight.cross(axis));
        let mut sides = Vec::new();
        for l in &lines {
            assert!(
                (visible_length(&bodies, l) - h).abs() < 1e-9,
                "{sight:?}: {l:?}"
            );
            assert_eq!(hidden_length(&bodies, l), 0.0, "{sight:?}");
            for t in [l.spans[0].t.min(), l.spans[0].t.max()] {
                let q = point(&bodies, l, t);
                let off = (q - place.origin()).dot(across);
                let along = (q - place.origin()).dot(axis);
                assert!((off.abs() - r).abs() < 1e-12, "{sight:?}: {off}");
                // On the axis' own sight plane the offset is the whole radius: no part of
                // the point is along the view.
                assert!((q - place.origin() - axis * along).dot(sight).abs() < 1e-12);
            }
            sides.push((point(&bodies, l, l.spans[0].t.mid()) - place.origin()).dot(across));
        }
        sides.sort_by(f64::total_cmp);
        assert!(sides[0] < 0.0 && sides[1] > 0.0, "{sight:?}: {sides:?}");
        agrees_cylinder(&bodies, &d, sight, place, r, h);
        seen += 1;
    }
    assert!(seen > 50, "{seen}");
}

fn agrees_cylinder(
    bodies: &[(&Brep, Frame)],
    d: &Drawing,
    sight: Vec3,
    place: Frame,
    r: f64,
    h: f64,
) {
    // The cylinder in its own frame: carry the point and the sight in.
    let local = |w: Vec3| v(w.dot(*place.x()), w.dot(*place.y()), w.dot(*place.z()));
    let ls = local(sight);
    agrees(bodies, d, sight, |q| {
        let lq = local(q - place.origin());
        let lq = p(lq.x, lq.y, lq.z);
        let (dx, dy, dz) = (-ls.x, -ls.y, -ls.z);
        let a = dx * dx + dy * dy;
        let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
        if a > 1e-300 {
            let b = lq.x * dx + lq.y * dy;
            let cc = lq.x * lq.x + lq.y * lq.y - r * r;
            let disc = b * b - a * cc;
            // A chord shorter than a micron across is a graze: the rim's own points lie on it.
            if disc <= 0.0 || 2.0 * disc.sqrt() / a.sqrt() < 1e-6 {
                return false;
            }
            s0 = (-b - disc.sqrt()) / a;
            s1 = (-b + disc.sqrt()) / a;
        }
        if dz.abs() > 1e-300 {
            let (u, w) = ((0.0 - lq.z) / dz, (h - lq.z) / dz);
            s0 = s0.max(u.min(w));
            s1 = s1.min(u.max(w));
        }
        s1 > 1e-7 && s1 - s0 > 1e-7
    });
}

// ---- boxes ----------------------------------------------------------------------------------

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> (Brep, Frame) {
    let doc = Document::default();
    let b = made::block(
        &Frame::WORLD,
        [mm(hi[0] - lo[0]), mm(hi[1] - lo[1]), mm(hi[2] - lo[2])],
        &doc,
    )
    .unwrap();
    (b.body, at(p(lo[0], lo[1], lo[2])))
}

/// A box behind a box, seen along y: the back box's two vertical edges at the front box's
/// side are hidden over the front box's height range, and nothing else is hidden.
#[test]
fn a_box_behind_a_box_hides_exactly_the_overlap() {
    // Front: x 0..3, z 1..2. Back: x 1..6, z 0..3, further along the view.
    let (front, ff) = cuboid([0.0, 0.0, 1.0], [3.0, 2.0, 2.0]);
    let (back, fb) = cuboid([1.0, 5.0, 0.0], [6.0, 7.0, 3.0]);
    let bodies = [(&front, ff), (&back, fb)];
    let w = v(0.0, 1.0, 0.0);
    let d = draw(&bodies, &view(w));
    assert_eq!(d.exhausted, None);
    let report = Report::of(&d);
    assert_eq!(
        (report.uncertain, report.pending_total()),
        (0, 0),
        "{report:?}"
    );
    // The back box's edges on its near face (y = 5): only the vertical at x = 1 is covered, for
    // z in 1..2, so its hidden length is 1. Those on its far face (y = 7) lie behind its own
    // faces: every one is hidden, 5 + 5 + 3 + 3 in all.
    let (mut near, mut far) = (0.0, 0.0);
    for l in d.lines.iter().filter(|l| l.body == 1) {
        let mid = point(&bodies, l, l.spans[0].t.mid());
        if (mid.y - 5.0).abs() < 1e-9 {
            near += hidden_length(&bodies, l);
        } else if (mid.y - 7.0).abs() < 1e-9 {
            far += hidden_length(&bodies, l);
            assert!(visible_length(&bodies, l) == 0.0, "{l:?}");
        }
    }
    assert!((near - 1.0).abs() < 1e-12, "{near}");
    assert!((far - 16.0).abs() < 1e-12, "{far}");
    // The front box hides none of its own near edges (y = 0): its far ones (y = 2) lie behind it.
    let front_seen: f64 = d
        .lines
        .iter()
        .filter(|l| l.body == 0 && (point(&bodies, l, l.spans[0].t.mid()).y).abs() < 1e-9)
        .map(|l| hidden_length(&bodies, l))
        .sum();
    assert_eq!(front_seen, 0.0);
    // And in other views the slabs agree.
    for dir in [v(0.3, 1.0, -0.1), v(-0.4, 1.0, 0.2), v(0.0, 1.0, 0.7)] {
        let d = draw(&bodies, &view(dir));
        let sight = unit(dir);
        agrees(&bodies, &d, sight, |q| {
            box_hides(q, sight, [0.0, 0.0, 1.0], [3.0, 2.0, 2.0])
                || box_hides(q, sight, [1.0, 5.0, 0.0], [6.0, 7.0, 3.0])
        });
    }
}

// ---- a plate with round holes -----------------------------------------------------------------

/// Every hole of a plate hides the same part of its bottom circle. The bottom circle (radius
/// `r`, at the far face of a plate `t` thick) is seen where the ray towards the eye stays in
/// the hole to its top rim: with `s = t tan(tilt)` the shift of the rim across the image,
/// where `cos(phi - phi0) >= s / 2r`. So the seen arc is `2 r acos(s / 2r)` and the rest of the
/// circle is hidden.
#[test]
fn every_hole_of_a_plate_hides_the_same_part_of_its_bottom_circle() {
    let doc = Document::default();
    let (r, t) = (2.0, 3.0);
    let holes: Vec<Hole> = (0..6)
        .map(|k| Hole {
            centre: [8.0 + 12.0 * f64::from(k % 3), 8.0 + 12.0 * f64::from(k / 3)],
            radius: r,
        })
        .collect();
    let plate = made::plate(&Frame::WORLD, [36.0, 24.0], mm(t), &holes, &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD)];
    // Looking down, tilted by `tan` in a few azimuths: the shift s = t tan.
    for (az, tan) in [(0.3, 0.2), (1.9, 0.5), (-2.4, 0.9), (4.0, 1.2), (0.0, 0.05)] {
        let dir = v(tan * fmath::cos(az), tan * fmath::sin(az), -1.0);
        let d = draw(&bodies, &view(dir));
        let report = Report::of(&d);
        assert_eq!(
            (report.uncertain, report.pending_total()),
            (0, 0),
            "{report:?}"
        );
        assert_eq!(report.unsupported, 0);
        let s = t * tan;
        let seen = 2.0 * r * fmath::acos((s / (2.0 * r)).min(1.0));
        let bottoms: Vec<_> = edge_circles(&bodies, &d, 0)
            .into_iter()
            .filter(|(_, c)| {
                (c.radius().mm() - r).abs() < 1e-12 && c.frame().origin().z.abs() < 1e-12
            })
            .collect();
        assert_eq!(bottoms.len(), 6, "{dir:?}");
        for (l, c) in bottoms {
            let total = l.spans.iter().map(|x| x.t.length()).sum::<f64>() * c.radius().mm();
            assert!((total - TAU * r).abs() < 1e-9, "{total}");
            let hid = hidden_length(&bodies, l);
            let want = TAU * r - seen;
            // The cuts are at roots certified to the resolution (1e-5 mm), not to rounding: each of the
            // two ends of the seen arc may be a zone off.
            assert!(
                (hid - want).abs() < CUT_ERROR,
                "{dir:?}: hidden {hid}, closed form {want}: {l:?}"
            );
        }
    }
}

/// The plate's whole drawing agrees with slabs and the bore's quadratic: a point is hidden
/// when its ray meets the plate's material, which is the slab less the holes' cylinders.
#[test]
fn a_plate_with_holes_is_decided_everywhere() {
    let doc = Document::default();
    let (r, t) = (2.0, 3.0);
    let centres = [[8.0, 8.0], [20.0, 8.0], [8.0, 20.0]];
    let holes: Vec<Hole> = centres
        .iter()
        .map(|&centre| Hole { centre, radius: r })
        .collect();
    let plate = made::plate(&Frame::WORLD, [30.0, 30.0], mm(t), &holes, &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD)];
    for dir in [
        v(0.2, 0.3, -1.0),
        v(-1.0, -1.0, -1.0),
        v(1.0, -2.0, -0.7),
        v(0.3, 0.1, -1.0),
    ] {
        let d = draw(&bodies, &view(dir));
        let sight = unit(dir);
        // The bores' bottom rims lie on their walls: the closed-form test above judges those.
        let on_wall = |q: Point3| {
            centres
                .iter()
                .any(|c| (fmath::hypot(q.x - c[0], q.y - c[1]) - r).abs() < 1e-4)
        };
        agrees_except(&bodies, &d, sight, on_wall, |q| {
            // The material along the ray: the slab's interval less each bore's.
            let Some((s0, s1)) = box_span(q, sight, [0.0, 0.0, 0.0], [30.0, 30.0, t]) else {
                return false;
            };
            let (mut a, b) = (s0.max(0.0), s1);
            if b - a < 1e-7 {
                return false;
            }
            // Bores cut the interval; the material is what is left. Sample it finely: the
            // pieces are intervals with ends at the bores' roots.
            let mut cuts: Vec<(f64, f64)> = Vec::new();
            for c in &centres {
                let (ox, oy) = (q.x - c[0], q.y - c[1]);
                let (dx, dy) = (-sight.x, -sight.y);
                let aa = dx * dx + dy * dy;
                if aa < 1e-300 {
                    if ox * ox + oy * oy < r * r {
                        cuts.push((f64::NEG_INFINITY, f64::INFINITY));
                    }
                    continue;
                }
                let bb = ox * dx + oy * dy;
                let cc = ox * ox + oy * oy - r * r;
                let disc = bb * bb - aa * cc;
                if disc > 0.0 && 2.0 * disc.sqrt() / aa.sqrt() > 1e-6 {
                    cuts.push(((-bb - disc.sqrt()) / aa, (-bb + disc.sqrt()) / aa));
                }
            }
            cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
            for (lo, hi) in cuts {
                // Material shorter than the resolution is the boundary, not a thing in the way.
                if lo - a > 1e-4 {
                    return true;
                }
                a = a.max(hi);
            }
            b - a > 1e-4
        });
    }
}

// ---- a ball cut by a plane --------------------------------------------------------------------

/// The cut ball's spherical face is the sphere less the cap: `contains_uv` of the foot of a
/// point of the sphere says inside where the point is on the kept side of the cut and outside
/// on the cap. (A check of the builder and of the face's region, before any drawing.)
#[test]
fn the_cut_balls_face_is_the_sphere_less_the_cap() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let made = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc).unwrap();
    let face = made.body.face(made.faces.sphere).unwrap();
    let (mut checked, mut wrong) = (0, Vec::new());
    for dir in spread(600) {
        let q = p(0.0, 0.0, 0.0) + unit(dir) * r;
        if (q.y - cut).abs() < 1e-3 {
            continue;
        }
        let inv = face
            .surface()
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        let Inversion::Inside(foot) = inv else {
            panic!("{q:?}: {inv:?}")
        };
        let got = face.contains_uv(foot.at);
        let want = if q.y < cut {
            UvSide::Inside
        } else {
            UvSide::Outside
        };
        checked += 1;
        // A point on the seam is within rounding of the face's boundary there.
        let on_seam = foot.at.x.abs() < 1e-9 || (foot.at.x - TAU).abs() < 1e-9;
        if got != Some(want) && !(on_seam && got == Some(UvSide::Near)) {
            wrong.push((q, foot.at, got));
        }
    }
    assert!(checked > 500);
    assert!(
        wrong.is_empty(),
        "{} of {checked}: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(8)]
    );
}

/// The ball's face has an inner loop (the cut) and a disc closes it: the body is a solid, its
/// silhouette is the great circle where it lies on the face, and every span agrees with the
/// ray test against the cut ball.
#[test]
fn a_sphere_with_an_inner_loop_keeps_its_interior_and_its_outline() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let made = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc).unwrap();
    let body = made.body;
    let bodies = [(&body, Frame::WORLD)];
    // A solid: inside at the centre, outside past the cut and far away.
    let stop = Stop::new();
    for (q, inside) in [
        (p(0.0, 0.0, 0.0), true),
        (p(0.0, 0.5, 0.0), true),
        (p(0.0, 2.0, 0.0), false),
        (p(0.0, -2.0, 0.0), true),
        (p(9.0, 0.0, 0.0), false),
    ] {
        let got = classify_point(&body, q, &mut Budget::unlimited(), &stop).unwrap();
        let solid = matches!(got, PointClass::In(r) if r != RegionId::OUTSIDE);
        assert_eq!(solid, inside, "{q:?}: {got:?}");
    }
    for dir in spread(40).into_iter().chain([
        v(0.0, -1.0, 0.0),
        v(0.0, 0.0, -1.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
    ]) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        let report = Report::of(&d);
        assert_eq!(report.uncertain, 0, "{sight:?}: {report:?}");
        assert_eq!(report.pending_total(), 0, "{sight:?}: {report:?}");
        // The cut circle itself is judged by the test after this one.
        let on_ring = |q: Point3| (q.y - cut).abs() < 1e-9;
        agrees_except(&bodies, &d, sight, on_ring, |q| {
            cut_ball_hides(q, sight, r, cut)
        });
        // Every drawn point of the sphere's silhouette is on the face: not beyond the cut.
        for l in silhouettes(&d) {
            for s in &l.spans {
                for k in 0..=10 {
                    let q = point(&bodies, l, s.t.min() + s.t.length() * f64::from(k) / 10.0);
                    assert!(q.y <= cut + 1e-9, "{sight:?}: {q:?}");
                }
            }
        }
    }
    // Seen down the z axis the silhouette is the great circle in the xy plane less its arc
    // beyond y = cut: it keeps R (pi + 2 asin(cut / R)).
    let d = draw(&bodies, &view(v(0.0, 0.0, -1.0)));
    let drawn: f64 = silhouettes(&d)
        .iter()
        .map(|l| l.spans.iter().map(|s| s.t.length()).sum::<f64>() * r)
        .sum();
    let want = r * (PI + 2.0 * fmath::asin(cut / r));
    assert!((drawn - want).abs() < 1e-9, "{drawn} against {want}");
}

// ---- a wire edge ------------------------------------------------------------------------------

/// An edge no face uses is drawn like any other: seen whole alone, and hidden behind a box
/// over exactly the box's image.
#[test]
fn an_edge_no_face_uses_is_drawn_like_any_other() {
    let doc = Document::default();
    let line = Curve::Line(scx_curve::Line::new(p(-2.0, 5.0, 1.0), v(1.0, 0.0, 0.0)).unwrap());
    let wire = made::wire(&line, Extent1d::new(0.0, 8.0).unwrap(), &doc).unwrap();
    let alone = [(&wire, Frame::WORLD)];
    let d = draw(&alone, &view(v(0.0, 1.0, 0.0)));
    assert_eq!(d.lines.len(), 1, "{d:#?}");
    assert!(matches!(d.lines[0].source, Source::Edge(_)));
    assert!((visible_length(&alone, &d.lines[0]) - 8.0).abs() < 1e-12);
    // Behind a box x 0..2 (the wire runs x -2..6 at y = 5, z = 1): hidden for x in 0..2.
    let (front, ff) = cuboid([0.0, 0.0, 0.0], [2.0, 2.0, 3.0]);
    let both = [(&front, ff), (&wire, Frame::WORLD)];
    let d = draw(&both, &view(v(0.0, 1.0, 0.0)));
    let l = d.lines.iter().find(|l| l.body == 1).unwrap();
    assert!((hidden_length(&both, l) - 2.0).abs() < 1e-12, "{l:?}");
    assert!((visible_length(&both, l) - 6.0).abs() < 1e-12, "{l:?}");
    // In front of it, nothing is hidden.
    let (back, fb) = cuboid([0.0, 8.0, 0.0], [2.0, 10.0, 3.0]);
    let both = [(&back, fb), (&wire, Frame::WORLD)];
    let d = draw(&both, &view(v(0.0, 1.0, 0.0)));
    let l = d.lines.iter().find(|l| l.body == 1).unwrap();
    assert_eq!(hidden_length(&both, l), 0.0);
    // Oblique, against slabs.
    for dir in [v(0.2, 1.0, -0.3), v(-0.5, 1.0, 0.2)] {
        let sight = unit(dir);
        let both = [(&front, ff), (&wire, Frame::WORLD)];
        let d = draw(&both, &view(dir));
        agrees(&both, &d, sight, |q| {
            box_hides(q, sight, [0.0, 0.0, 0.0], [2.0, 2.0, 3.0])
        });
    }
}

// ---- many placed bodies -------------------------------------------------------------------------

/// The world box of a block of `size` placed by `f` (a quarter turn about z at most).
fn world_box(size: [f64; 3], f: &Frame) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for k in 0..8 {
        let local = [
            if k & 1 == 0 { 0.0 } else { size[0] },
            if k & 2 == 0 { 0.0 } else { size[1] },
            if k & 4 == 0 { 0.0 } else { size[2] },
        ];
        let q = f.origin() + *f.x() * local[0] + *f.y() * local[1] + *f.z() * local[2];
        for (i, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            lo[i] = lo[i].min(c);
            hi[i] = hi[i].max(c);
        }
    }
    (lo, hi)
}

/// A few hundred placements of one block draw as one drawing, every span decided and agreeing
/// with the slabs of every placed box; permuting the placements moves only their own lines
/// (bit for bit), and removing one changes only the bodies on its row, the only ones that can
/// see it along this view.
#[test]
fn a_few_hundred_placements_draw_as_one() {
    let doc = Document::default();
    let size = [2.0, 1.0, 1.5];
    let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
    let (nx, ny) = (15, 15);
    let frames = made::grid(nx, ny, 3.0).unwrap();
    assert_eq!(frames.len(), 225);
    let bodies: Vec<(&Brep, Frame)> = frames.iter().map(|f| (&block, *f)).collect();
    // Along the grid's x axis, tilted down: a body can hide only others on its own row.
    let dir = v(1.0, 0.0, -0.4);
    let w = view(dir);
    let d = draw(&bodies, &w);
    let report = Report::of(&d);
    assert_eq!(
        (report.uncertain, report.pending_total(), report.unsupported),
        (0, 0, 0),
        "{report:?}"
    );
    assert!(report.hidden > 0 && report.visible > 0);
    let boxes: Vec<_> = frames.iter().map(|f| world_box(size, f)).collect();
    let sight = unit(dir);
    // Slabs of the row's boxes only, which is all that can hide a point of that row; the
    // truth for the whole scene is every box, checked on a sample of bodies.
    for line in d.lines.iter().filter(|l| l.body % 7 == 0) {
        for s in &line.spans {
            for k in 1..10 {
                let t = s.t.min() + s.t.length() * f64::from(k) / 10.0;
                let q = point(&bodies, line, t);
                let want = boxes.iter().any(|(lo, hi)| box_hides(q, sight, *lo, *hi));
                assert_eq!(
                    matches!(s.visibility, Visibility::Hidden { .. }),
                    want,
                    "body {}: {:?} at {t}: {line:?}",
                    line.body,
                    line.source
                );
            }
        }
    }
    // Permuted: the same drawing, line for line (cut positions to rounding: the two orders
    // meet the same pair of curves the other way round).
    let same_line = |a: &DrawnLine, b: &DrawnLine, what: &str| {
        let (ma, mb) = (merged(a), merged(b));
        assert_eq!(ma.len(), mb.len(), "{what}: {a:?} against {b:?}");
        for (x, y) in ma.iter().zip(&mb) {
            assert!(
                x.2 == y.2 && (x.0 - y.0).abs() < 1e-9 && (x.1 - y.1).abs() < 1e-9,
                "{what}: {x:?} against {y:?}"
            );
        }
    };
    let order: Vec<usize> = (0..bodies.len()).rev().collect();
    let turned: Vec<(&Brep, Frame)> = order.iter().map(|&i| bodies[i]).collect();
    let dp = draw(&turned, &w);
    assert_eq!(dp.lines.len(), d.lines.len());
    for line in &dp.lines {
        let original = order[line.body];
        let same: Vec<&DrawnLine> = d
            .lines
            .iter()
            .filter(|l| l.body == original && l.source == line.source)
            .collect();
        assert_eq!(same.len(), 1);
        same_line(same[0], line, &format!("permuted, body {original}"));
    }
    // Removed: the placement in the middle of row 7. Every body off that row draws as before.
    let gone = 7 * nx + 5;
    let fewer: Vec<(&Brep, Frame)> = bodies
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != gone)
        .map(|(_, b)| *b)
        .collect();
    let dr = draw(&fewer, &w);
    let mut compared = 0;
    for line in &dr.lines {
        let original = if line.body >= gone {
            line.body + 1
        } else {
            line.body
        };
        if original / nx == 7 {
            continue;
        }
        let same: Vec<&DrawnLine> = d
            .lines
            .iter()
            .filter(|l| l.body == original && l.source == line.source)
            .collect();
        assert_eq!(same.len(), 1);
        same_line(same[0], line, &format!("removed, body {original}"));
        compared += 1;
    }
    assert!(compared > 2000, "{compared}");
}

// ---- the named parts ----------------------------------------------------------------------------

/// Drawings are done on the named list: every part of it drawn in every view with no
/// `uncertain` span, the budget never short, every body's faces supported, and no span
/// pending.
#[test]
fn the_named_parts_draw_with_no_uncertain_span() {
    let mut worst: Vec<(String, Report)> = Vec::new();
    for part in common::primitives().into_iter().chain(common::booleans()) {
        let bodies = part.scene();
        let mut total = Report::default();
        // The Boolean results are large (a gear is thousands of spans): two views each.
        let dirs = common::views();
        let dirs = if part.bodies.len() == 1 && common::PRIMITIVES.contains(&part.name.as_str()) {
            dirs
        } else {
            vec![dirs[1], dirs[5]]
        };
        for dir in dirs {
            let d = draw(&bodies, &view(dir));
            let r = Report::of(&d);
            assert_eq!(r.uncertain, 0, "{}: {dir:?}: {r:?}", part.name);
            assert!(!r.exhausted, "{}: {dir:?}", part.name);
            total.add(&r);
        }
        worst.push((part.name, total));
    }
    for (name, r) in &worst {
        eprintln!(
            "{name}: lines {} spans {} visible {} hidden {} pending {:?} unsupported faces {}",
            r.lines, r.spans, r.visible, r.hidden, r.pending, r.unsupported
        );
    }
    // Nothing is pending: the T-pipe's NURBS saddle is drawn as chords (PF1462), and so is a
    // torus's contour (PF1506).
    let offenders: Vec<_> = worst
        .iter()
        .filter(|(_, r)| r.pending_total() > 0 || r.unsupported > 0)
        .collect();
    assert!(offenders.is_empty(), "not done: {offenders:?}");
}

/// A budget that is not enough never gives a drawing with no `uncertain` span, so none means
/// decided: below the least complete budget every call refuses or has uncertain spans.
#[test]
fn a_short_budget_never_draws_complete() {
    let part = common::primitives()
        .into_iter()
        .find(|p| p.name == "plate with 6 holes")
        .unwrap();
    let bodies = part.scene();
    let w = view(v(0.3, 0.2, -1.0));
    let complete = |limit: u64| match draw_with(&bodies, &w, &settings_with(limit)) {
        Ok(d) => Report::of(&d).uncertain == 0 && d.exhausted.is_none(),
        Err(_) => false,
    };
    let mut hi = 1u64;
    while !complete(hi) {
        hi *= 2;
        assert!(hi < 1 << 40);
    }
    let mut lo = hi / 2;
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if complete(mid) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let (mut refused, mut partial) = (0, 0);
    for limit in (0..hi).step_by(usize::try_from(hi / 400 + 1).unwrap()) {
        match draw_with(&bodies, &w, &settings_with(limit)) {
            Err(_) => refused += 1,
            Ok(d) => {
                assert!(
                    Report::of(&d).uncertain > 0 || d.exhausted.is_some(),
                    "{limit} of {hi}"
                );
                partial += 1;
            }
        }
    }
    eprintln!(
        "least complete budget {hi}: {refused} budgets below it refuse, {partial} draw with uncertain spans"
    );
    assert!(refused + partial > 0);
}

/// Drawing twice gives the same bits, the named parts included.
#[test]
fn the_named_parts_draw_the_same_bits_twice() {
    for part in common::primitives() {
        let bodies = part.scene();
        let w = view(v(1.0, -2.0, 0.5));
        assert_eq!(draw(&bodies, &w), draw(&bodies, &w), "{}", part.name);
    }
}

/// Where the cut circle's image touches the ball's outline (at the two points where the circle
/// meets the silhouette) the visibility of the circle changes, and the drawing cuts it at both
/// touches in every view, to the resolution: the seen length of the rim is its closed form.
/// The touch at the silhouette's end is not always found between the rounded images (they may
/// miss by a rounding), so the drawing cuts the rim where the silhouette's trim met it in closed
/// form (research 74 §55b).
#[test]
fn the_cut_balls_rim_is_cut_where_it_touches_the_outline() {
    let doc = Document::default();
    let (r, cut) = (2.5, 1.0);
    let body = made::cut_sphere(&Frame::WORLD, mm(r), mm(cut), &doc)
        .unwrap()
        .body;
    let bodies = [(&body, Frame::WORLD)];
    let rho = (r * r - cut * cut).sqrt();
    let (mut wrong, mut views, mut worst) = (Vec::new(), 0, 0.0_f64);
    for dir in spread(60) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        views += 1;
        // The rim, c + rho (cos th e1 + sin th e2) about c = (0, cut, 0) in the plane y = cut,
        // is hidden where the ray towards the eye enters the ball below the cut: where the
        // sight looks towards +y and the point is on the far half (q . sight > 0). So the
        // seen arc is where cos(th - phi) < k, k = -cut sight.y / (rho |sight across y|),
        // of length rho (2 pi - 2 acos k); with the sight towards -y the rim is seen whole.
        let across = fmath::hypot(sight.x, sight.z);
        let want = if sight.y <= 0.0 || across == 0.0 {
            TAU * rho
        } else {
            let k = -cut * sight.y / (rho * across);
            rho * (TAU - 2.0 * fmath::acos(k.clamp(-1.0, 1.0)))
        };
        let rims = edge_circles(&bodies, &d, 0);
        assert_eq!(rims.len(), 1, "{sight:?}");
        let seen = visible_length(&bodies, rims[0].0);
        // Seen edge on (sight.y = 0) the rim lies in the cut disc's own plane, which hides
        // its far half by the closed-face convention: no closed form to hold it to.
        if sight.y.abs() > 1e-9 {
            worst = worst.max((seen - want).abs());
        }
        let bad = d.lines.iter().any(|l| {
            l.spans.iter().any(|s| {
                (1..10).any(|k| {
                    let q = point(&bodies, l, s.t.min() + s.t.length() * f64::from(k) / 10.0);
                    (q.y - cut).abs() < 1e-9
                        && matches!(s.visibility, Visibility::Hidden { .. })
                            != cut_ball_hides(q, sight, r, cut)
                })
            })
        });
        if bad {
            wrong.push(sight);
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {views} views: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(3)]
    );
    assert!(worst < CUT_ERROR, "{worst}");
}

// ---- the shadow of an outline not known ---------------------------------------------------------

/// The pin's shadow cuts (`shadow_cuts`, `in_shadow`): a box's edge behind the T-pipe, whose
/// edges are NURBS curves with no exact image, waits on that outline only where it runs inside
/// the T-pipe's image box, and not where a known face hides it; outside the box it is decided.
#[test]
fn an_edge_waits_on_an_unknown_outline_only_inside_its_box() {
    use scx_num::vector3d::Axis;
    let pipe = common::booleans()
        .into_iter()
        .find(|n| n.name == "tpipe")
        .unwrap();
    let body = &pipe.bodies[0].0;
    let b = body.bounding_box().unwrap();
    let (x0, x1) = (b.min_at(Axis::X), b.max_at(Axis::X));
    let (y1, z) = (
        b.max_at(Axis::Y),
        0.5 * (b.min_at(Axis::Z) + b.max_at(Axis::Z)),
    );
    let (back, fb) = cuboid(
        [x0 - 10.0, y1 + 10.0, z - 0.05],
        [x1 + 10.0, y1 + 12.0, z + 0.05],
    );
    let bodies = [(body, Frame::WORLD), (&back, fb)];
    let d = draw(&bodies, &view(v(0.0, 1.0, 0.0)));
    assert_eq!(d.exhausted, None);
    let (mut outside, mut inside) = (0, 0);
    for l in d.lines.iter().filter(|l| l.body == 1) {
        // the box's edges on its near face (the far ones lie behind its own faces)
        if (point(&bodies, l, l.spans[0].t.mid()).y - (y1 + 10.0)).abs() > 1e-9 {
            continue;
        }
        for s in &l.spans {
            let x = point(&bodies, l, s.t.mid()).x;
            if x < x0 - 1e-3 || x > x1 + 1e-3 {
                outside += 1;
                assert_eq!(s.visibility, Visibility::Visible, "x {x}: {s:?}");
            } else {
                // inside the box a span is hidden by a known face (an outline can only hide
                // more) or waits on the outline: never left visible unchecked
                assert!(
                    matches!(
                        s.visibility,
                        Visibility::Hidden { .. }
                            | Visibility::Pending(scx_hlr::Pending::Outline { .. })
                    ),
                    "x {x}: {s:?}"
                );
                inside += 1;
            }
        }
    }
    assert!(outside > 0, "spans outside the box are decided");
    assert!(inside > 0, "spans inside the box are hidden or wait");
}

// ---- spline edges (PF1462) ----------------------------------------------------------------

/// The span of the ray from `q` towards the eye (along `-sight`) inside the closed cylinder of
/// radius `r` about the axis `k` (0, 1, 2 for x, y, z) through the origin, between `lo` and
/// `hi` along it; `None` when it misses, only grazes it (a chord under a micron) or holds no
/// more of the ray than 1e-5 beyond `q`.
fn cylinder_span(q: Point3, sight: Vec3, k: usize, r: f64, lo: f64, hi: f64) -> Option<(f64, f64)> {
    let (qa, da) = ([q.x, q.y, q.z], [-sight.x, -sight.y, -sight.z]);
    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
    let a = da[i] * da[i] + da[j] * da[j];
    let (mut s0, mut s1) = (f64::NEG_INFINITY, f64::INFINITY);
    if a > 1e-300 {
        let b = qa[i] * da[i] + qa[j] * da[j];
        let c = qa[i] * qa[i] + qa[j] * qa[j] - r * r;
        let disc = b * b - a * c;
        if disc <= 0.0 || 2.0 * disc.sqrt() / a.sqrt() < 1e-6 {
            return None;
        }
        s0 = (-b - disc.sqrt()) / a;
        s1 = (-b + disc.sqrt()) / a;
    } else if qa[i] * qa[i] + qa[j] * qa[j] > r * r {
        return None;
    }
    if da[k].abs() > 1e-300 {
        let (u, w) = ((lo - qa[k]) / da[k], (hi - qa[k]) / da[k]);
        s0 = s0.max(u.min(w));
        s1 = s1.min(u.max(w));
    } else if qa[k] < lo || qa[k] > hi {
        return None;
    }
    // the saddle is a fitted curve: its points lie on the cylinders to its fit, not exactly,
    // so a ray leaving one passes inside it for a few nanometres
    (s1 > 1e-5 && s1 - s0 > 1e-5).then_some((s0, s1))
}

/// The pin's spline edges (`hlr.rs` `screen_samples`, docs/drawing-hlr.md "Spline and
/// intersection edges"): the T-pipe (a z cylinder of radius 2 over `[-10, 10]` and a y branch
/// of radius 1.5 over `[0, 10]`) has a NURBS saddle edge, the two cylinders' quartic, which
/// hidden lines draw as chords of its exact points. In twelve views every span of every line
/// is decided and agrees at nine points with the closed form: a point is hidden where the ray
/// to the eye enters either cylinder. The drawing owes the chords' proof.
#[test]
fn a_tpipes_saddle_edge_is_drawn_and_agrees_with_the_closed_form() {
    let pipe = common::booleans()
        .into_iter()
        .find(|n| n.name == "tpipe")
        .unwrap();
    let body = &pipe.bodies[0].0;
    assert!(body.edges().any(|e| matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Nurbs(_),
            ..
        }
    )));
    let bodies = [(body, Frame::WORLD)];
    let mut drawn = 0;
    for dir in spread(12) {
        let sight = unit(dir);
        let d = draw(&bodies, &view(dir));
        assert!(
            d.owed.contains(&scx_num::cert::Owed::SplineChords),
            "{sight:?}"
        );
        agrees(&bodies, &d, sight, |q| {
            cylinder_span(q, sight, 2, 2.0, -10.0, 10.0).is_some()
                || cylinder_span(q, sight, 1, 1.5, 0.0, 10.0).is_some()
        });
        drawn += d
            .lines
            .iter()
            .filter(|l| matches!(l.source, Source::Edge(e) if matches!(body.edge(e).unwrap().shape(), EdgeShape::Curve { curve: Curve::Nurbs(_), .. })))
            .count();
    }
    assert!(drawn >= 12, "{drawn}");
}

// ---- covers (research 88 PF2497, the pin's `cover` and `split_folded`, #27342) ---------

/// A block `size` on the XY plane with a blind hole of radius `r` about `at`, from its top
/// down to `z = floor`.
fn blind_hole_block(size: [f64; 3], at_xy: [f64; 2], r: f64, floor: f64) -> Brep {
    let doc = Document::default();
    let block = made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
    let drill = made::cylinder(
        &at(p(at_xy[0], at_xy[1], floor)),
        mm(r),
        mm(size[2] - floor + 5.0),
        &doc,
    )
    .unwrap()
    .body;
    let settings = scx_brep::op::Settings::new();
    let mut scratch = scx_brep::op::Scratch::new();
    let stop = Stop::new();
    let mut cx =
        scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    scx_boolean::boolean(&block, &drill, scx_boolean::BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The drawn line of the hole's floor: the circle edge on `z = floor`.
fn floor_line<'d>(d: &'d Drawing, b: &Brep, floor: f64) -> &'d DrawnLine {
    let mut lines = d.lines.iter().filter(|l| {
        l.body == 0
            && matches!(l.source, Source::Edge(e) if matches!(
                b.edge(e).unwrap().shape(),
                EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.frame().origin().z == floor
            ))
    });
    let line = lines.next().expect("the floor is drawn");
    assert!(lines.next().is_none(), "one floor edge");
    line
}

/// The screen extents of a circle's drawn (not covered) spans, by its screen coordinate
/// along the image: `s(t) = c + a cos t + b sin t` taken at `0, pi/2, pi`, each span's
/// extent from its ends and the turns `atan2(b, a) + k pi` inside it.
fn drawn_extents(bodies: &[(&Brep, Frame)], line: &DrawnLine, view: &View) -> Vec<[f64; 2]> {
    let o = point(bodies, line, 0.0);
    let im = |t: f64| view.screen(point(bodies, line, t), o);
    let (e0, e1) = (im(0.0), im(PI));
    let along = {
        let d = e1 - e0;
        d / d.length()
    };
    let s = |t: f64| (im(t) - e0).dot(along);
    let c = 0.5 * (s(0.0) + s(PI));
    let (a, b) = (s(0.0) - c, s(0.5 * PI) - c);
    let phi = fmath::atan2(b, a);
    let mut out = Vec::new();
    for sp in line.spans.iter().filter(|sp| sp.cover == Cover::Drawn) {
        let (t0, t1) = (sp.t.min(), sp.t.max());
        let mut vals = vec![s(t0), s(t1)];
        let mut k = ((t0 - phi) / PI).ceil();
        while phi + k * PI < t1 {
            vals.push(s(phi + k * PI));
            k += 1.0;
        }
        let lo = vals.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        out.push([lo, hi]);
    }
    out
}

/// The drawn length (the extents' sum) and reach (the farthest two drawn points).
fn drawn_and_reach(ext: &[[f64; 2]]) -> (f64, f64) {
    let drawn = ext.iter().map(|e| e[1] - e[0]).sum();
    let lo = ext.iter().map(|e| e[0]).fold(f64::INFINITY, f64::min);
    let hi = ext.iter().map(|e| e[1]).fold(f64::NEG_INFINITY, f64::max);
    (drawn, hi - lo)
}

/// Ported from the pin (#27342): seen edge-on from the front and sides, a blind hole's
/// floor is hidden, and its circle, which folds onto one segment of the floor's diameter, is
/// drawn once: the way back lies under the way out.
#[test]
fn the_flat_bottom_of_a_blind_hole_is_hidden_in_the_front_and_side_views() {
    let up = v(0.0, 0.0, 1.0);
    for (size, at_xy, floor) in [
        ([40.0, 30.0, 20.0], [20.0, 15.0], 8.0),
        ([40.0, 30.0, 20.0], [13.7, 11.3], 5.1),
        ([15.5, 15.5, 20.0], [7.75, 7.75], 10.0),
    ] {
        let b = blind_hole_block(size, at_xy, 7.5, floor);
        for (d, off) in [
            (v(0.0, 1.0, 0.0), p(0.0, 0.0, 0.0)),
            (v(0.0, 1.0, 0.0), p(12345.6, -9876.5, 3456.7)),
            (v(0.0, -1.0, 0.0), p(0.0, 0.0, 0.0)),
            (v(1.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
            (v(-1.0, 0.0, 0.0), p(0.0, 0.0, 0.0)),
            (v(0.6, 0.8, 0.0), p(0.0, 0.0, 0.0)),
            (v(0.6, 0.8, 0.0), p(-7654.3, 8765.4, 23456.7)),
            (v(-0.28, 0.96, 0.0), p(0.0, 0.0, 0.0)),
        ] {
            let view = View::new(d, up).unwrap();
            let bodies = [(&b, at(off))];
            let drawing = draw(&bodies, &view);
            let bottom = floor_line(&drawing, &b, floor);
            assert!(
                bottom
                    .spans
                    .iter()
                    .all(|s| matches!(s.visibility, Visibility::Hidden { .. })),
                "{size:?} {at_xy:?} seen along {d:?}: {:?}",
                bottom.spans
            );
            let (drawn, reach) = drawn_and_reach(&drawn_extents(&bodies, bottom, &view));
            assert!(
                (drawn - 15.0).abs() < 1e-6,
                "{size:?} {at_xy:?} seen along {d:?}: {drawn} mm drawn of a 15 mm floor: {:?}",
                bottom.spans
            );
            assert!(
                (reach - 15.0).abs() < 1e-6,
                "{size:?} {at_xy:?} seen along {d:?}: the floor reaches over {reach} mm"
            );
        }
    }
}

/// Ported from the pin (#27342): turned in the view's plane and far from the origin (twice,
/// mirrored), the floor still folds onto one segment.
#[test]
fn a_far_turned_blind_holes_flat_bottom_is_drawn_once() {
    let b = blind_hole_block([40.0, 30.0, 20.0], [20.0, 15.0], 7.5, 8.0);
    // a turn (0.6, 0.8) about Z, then one (0.8, 0.6) about Y, which the view looks along
    let far = |sign: f64| {
        Frame::new(
            p(234_567.8 * sign, 5.0 * sign, -345_678.9 * sign),
            v(0.6, 0.0, 0.8),
            v(0.48, 0.8, -0.36),
        )
        .unwrap()
    };
    let bodies = [(&b, far(1.0)), (&b, far(-1.0))];
    let view = View::new(v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)).unwrap();
    let drawing = draw(&bodies, &view);
    let bottom = floor_line(&drawing, &b, 8.0);
    let (drawn, reach) = drawn_and_reach(&drawn_extents(&bodies, bottom, &view));
    assert!(
        (drawn - 15.0).abs() < 1e-6,
        "{drawn} mm drawn of a 15 mm floor: {:?}",
        bottom.spans
    );
    assert!(
        (reach - 15.0).abs() < 1e-6,
        "the floor reaches over {reach} mm"
    );
}

/// Ported from the pin (#27342): tilted 1e-9 off edge-on the floor is no longer exactly a
/// folded segment; it may be drawn twice, but none of its length goes missing.
#[test]
fn a_blind_holes_flat_bottom_seen_a_hair_off_edge_on_loses_no_length() {
    let b = blind_hole_block([40.0, 30.0, 20.0], [20.0, 15.0], 7.5, 8.0);
    let bodies = [(&b, Frame::WORLD)];
    for tilt in [1e-9, -1e-9] {
        let view = View::new(v(0.0, 1.0, tilt), v(0.0, 0.0, 1.0)).unwrap();
        let drawing = draw(&bodies, &view);
        let bottom = floor_line(&drawing, &b, 8.0);
        let (drawn, _) = drawn_and_reach(&drawn_extents(&bodies, bottom, &view));
        assert!(
            drawn > 15.0 - 1e-6,
            "tilt {tilt}: {drawn} mm drawn of a 15 mm floor"
        );
    }
}

/// Ported from the pin: two boxes sharing a face draw each of its four edges once: the
/// second box's edge lies under the first's (seen or hidden alike).
#[test]
fn two_touching_boxes_draw_each_shared_edge_once() {
    let doc = Document::default();
    let a = made::block(&Frame::WORLD, [10.0; 3].map(mm), &doc)
        .unwrap()
        .body;
    let bodies = [(&a, Frame::WORLD), (&a, at(p(10.0, 0.0, 0.0)))];
    let view = View::new(v(-1.0, -0.7, -0.5), v(0.0, 0.0, 1.0)).unwrap();
    let d = draw(&bodies, &view);
    assert!(
        d.lines
            .iter()
            .flat_map(|l| &l.spans)
            .all(|s| s.visibility != Visibility::Uncertain),
        "no uncertain span"
    );
    // each edge of the shared face (x = 10), drawn over its length once in all
    let on_shared = |l: &DrawnLine| {
        let (q0, q1) = (point(&bodies, l, 0.0), point(&bodies, l, 1.0));
        matches!(l.source, Source::Edge(_))
            && (q0.x - 10.0).abs() < 1e-9
            && (q1.x - 10.0).abs() < 1e-9
    };
    let mut seen = 0;
    for l in d.lines.iter().filter(|l| l.body == 0 && on_shared(l)) {
        let same = |m: &DrawnLine| {
            m.body == 1
                && on_shared(m)
                && [0.0, 1.0].iter().all(|&t| {
                    let q = point(&bodies, l, t);
                    [0.0, 1.0]
                        .iter()
                        .any(|&s| point(&bodies, m, s).distance(q) < 1e-9)
                })
        };
        let twin = d
            .lines
            .iter()
            .find(|m| same(m))
            .expect("the second box's edge");
        let drawn = |m: &DrawnLine| -> f64 {
            m.spans
                .iter()
                .filter(|s| s.cover == Cover::Drawn)
                .map(|s| s.t.length())
                .sum::<f64>()
                / m.spans.iter().map(|s| s.t.length()).sum::<f64>()
        };
        let once = drawn(l) + drawn(twin);
        assert!(
            (once - 1.0).abs() < 1e-9,
            "a shared edge drawn {once} times"
        );
        seen += 1;
    }
    assert_eq!(seen, 4);
}

/// Seen along their axes, each round hole's two rims are one circle on the sheet, and the
/// far rim lies under the near one. A plate of many holes is the scaling case of the cover
/// test (PF2569): a rim is cut into thousands of chords at the zone, and each chord is judged
/// only against the coverer's chords near it, so the drawing stays linear in the rims.
#[test]
fn each_holes_far_rim_lies_under_its_near_rim_seen_along_the_axes() {
    let doc = Document::default();
    let (r, t) = (6.0, 4.0);
    let (nx, ny) = (6, 4);
    let holes: Vec<Hole> = (0..nx * ny)
        .map(|k| Hole {
            centre: [
                10.0 + 15.0 * f64::from(k % nx),
                10.0 + 15.0 * f64::from(k / nx),
            ],
            radius: r,
        })
        .collect();
    let size = [15.0 * f64::from(nx) + 5.0, 15.0 * f64::from(ny) + 5.0];
    let plate = made::plate(&Frame::WORLD, size, mm(t), &holes, &doc)
        .unwrap()
        .body;
    let bodies = [(&plate, Frame::WORLD)];
    for dir in [v(0.0, 0.0, -1.0), v(0.0, 0.0, 1.0)] {
        let d = draw(&bodies, &view(dir));
        let rims = edge_circles(&bodies, &d, 0);
        assert_eq!(rims.len(), 2 * holes.len(), "{dir:?}");
        let mut under = 0;
        for (l, c) in &rims {
            let o = c.frame().origin();
            // the rim nearer the eye: z = t looking down, z = 0 looking up
            let near_z = if dir.z < 0.0 { t } else { 0.0 };
            if (o.z - near_z).abs() < 1e-12 {
                assert!(
                    l.spans.iter().all(|s| s.cover == Cover::Drawn),
                    "{dir:?}: {l:?}"
                );
                continue;
            }
            let twin = rims
                .iter()
                .position(|(_, m)| {
                    let q = m.frame().origin();
                    (q.z - near_z).abs() < 1e-12 && fmath::hypot(q.x - o.x, q.y - o.y) < 1e-12
                })
                .map(|k| &rims[k].0)
                .expect("the near rim");
            let twin_at = d
                .lines
                .iter()
                .position(|m| core::ptr::eq(m, *twin))
                .unwrap();
            assert!(
                l.spans
                    .iter()
                    .all(|s| s.cover == Cover::Under { line: twin_at }),
                "{dir:?}: {:?}",
                l.spans
            );
            under += 1;
        }
        assert_eq!(under, holes.len(), "{dir:?}");
    }
}

/// How many placed cylinders [`a_row_of_cylinders_seen_down_their_axes_draws_each_far_rim_under`]
/// draws.
const ROW: usize = 64;

/// A row of placed cylinders seen straight down their axes: each one's two rims are one
/// circle on the sheet, and the far rim lies under the near one (the scaling case of PF2569,
/// where every rim's thousands of chords were judged against every chord of its twin).
#[test]
fn a_row_of_cylinders_seen_down_their_axes_draws_each_far_rim_under() {
    let doc = Document::default();
    let axis_y = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)).unwrap();
    let body = made::cylinder(&axis_y, mm(5.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let bodies: Vec<(&Brep, Frame)> = (0..ROW)
        .map(|k| (&body, at(p(20.0 * k as f64, 0.0, 0.0))))
        .collect();
    let d = draw(
        &bodies,
        &View::new(v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)).unwrap(),
    );
    let report = Report::of(&d);
    assert_eq!(
        (report.uncertain, report.pending_total()),
        (0, 0),
        "{report:?}"
    );
    for k in 0..ROW {
        let rims = edge_circles(&bodies, &d, k);
        assert_eq!(rims.len(), 2, "placement {k}");
        // looking along +y, the rim at y = 0 is the near one
        let (near, far) = if rims[0].1.frame().origin().y.abs() < 1e-12 {
            (rims[0].0, rims[1].0)
        } else {
            (rims[1].0, rims[0].0)
        };
        let near_at = d.lines.iter().position(|m| core::ptr::eq(m, near)).unwrap();
        assert!(
            near.spans.iter().all(|s| s.cover == Cover::Drawn),
            "placement {k}: {near:?}"
        );
        assert!(
            far.spans
                .iter()
                .all(|s| s.cover == Cover::Under { line: near_at }),
            "placement {k}: {:?}",
            far.spans
        );
    }
}

/// Ported from the pin: a 5 mm cube and a box 100 m away; coincidence is judged at the
/// drawing's zone, not at a part of the scene's size, so none of the cube's seen edges is
/// taken as lying on another.
#[test]
fn far_apart_bodies_do_not_merge_nearby_visible_edges() {
    let doc = Document::default();
    let near = made::block(&Frame::WORLD, [5.0; 3].map(mm), &doc)
        .unwrap()
        .body;
    let far = made::block(&Frame::WORLD, [1.0; 3].map(mm), &doc)
        .unwrap()
        .body;
    let bodies = [
        (&near, Frame::WORLD),
        (&far, at(p(100_000.0, 100_000.0, 100_000.0))),
    ];
    let view = View::new(v(-1.0, -0.7, -0.4), v(0.0, 0.0, 1.0)).unwrap();
    let d = draw(&bodies, &view);
    let covered = d
        .lines
        .iter()
        .filter(|l| l.body == 0)
        .flat_map(|l| &l.spans)
        .filter(|s| s.visibility == Visibility::Visible && s.cover != Cover::Drawn)
        .count();
    assert_eq!(covered, 0);
}

// ---- #19078: a circle seen edge-on is one line on paper (the pin's `join_edge_on`) ----------

/// The four side views and the phases of the circles' start: the app's 35.1 degrees (#19078)
/// and others on either side of each fold.
const EDGE_ON_VIEWS: [[f64; 3]; 4] = [
    [1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, -1.0, 0.0],
];
const EDGE_ON_PHASES: [f64; 5] = [0.3, 0.6131, 2.0, 3.5, 4.0];

/// A cylinder of radius `r` and height `h` on the XY plane whose rims start (their seam) at
/// the angle `phase` about Z.
fn cylinder_phased(r: f64, h: f64, phase: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(fmath::cos(phase), fmath::sin(phase), 0.0),
    )
    .unwrap();
    made::cylinder(&frame, mm(r), mm(h), &doc).unwrap().body
}

/// The drawn lines of `b`'s (body 0's) circle edges.
fn rim_lines<'d>(d: &'d Drawing, b: &Brep) -> Vec<&'d DrawnLine> {
    d.lines
        .iter()
        .filter(|l| {
            l.body == 0
                && matches!(l.source, Source::Edge(e) if matches!(
                    b.edge(e).unwrap().shape(),
                    EdgeShape::Curve { curve: Curve::Circle(_), .. }
                ))
        })
        .collect()
}

/// Ported from the pin (#19078, `an_edge_on_circle_is_one_line_wherever_its_seam_is`): seen
/// side-on, a circle is a straight line 2r long. Where its start falls (the seam) must not
/// split that line in two: the join showed as a dot on the sheet.
#[test]
fn an_edge_on_circle_is_one_line_wherever_its_seam_is() {
    let (r, h) = (10.0, 30.0);
    for phase in EDGE_ON_PHASES {
        for dir in EDGE_ON_VIEWS {
            let b = cylinder_phased(r, h, phase);
            let bodies = [(&b, Frame::WORLD)];
            let view = View::new(v(dir[0], dir[1], dir[2]), v(0.0, 0.0, 1.0)).unwrap();
            let d = draw(&bodies, &view);
            let rims = rim_lines(&d, &b);
            assert_eq!(rims.len(), 2, "phase {phase} view {dir:?}");
            for line in rims {
                let what = format!("phase {phase} view {dir:?}: {:?}", line.spans);
                let drawn: Vec<_> = line
                    .spans
                    .iter()
                    .filter(|s| s.cover == Cover::Drawn)
                    .collect();
                assert_eq!(drawn.len(), 1, "{what}");
                assert_eq!(drawn[0].visibility, Visibility::Visible, "{what}");
                let ext = drawn_extents(&bodies, line, &view);
                let (len, _) = drawn_and_reach(&ext);
                assert!((len - 2.0 * r).abs() < 1e-9, "{what}: the line is {len} mm");
            }
        }
    }
}

/// Ported from the pin (#19078, `an_edge_on_circle_is_drawn_once`): the two halves of a
/// circle seen side-on lie on one line: drawn, they cover it once, so what is drawn adds up
/// to 2r.
#[test]
fn an_edge_on_circle_is_drawn_once() {
    let (r, h) = (10.0, 30.0);
    for phase in EDGE_ON_PHASES {
        for dir in EDGE_ON_VIEWS {
            let b = cylinder_phased(r, h, phase);
            let bodies = [(&b, Frame::WORLD)];
            let view = View::new(v(dir[0], dir[1], dir[2]), v(0.0, 0.0, 1.0)).unwrap();
            let d = draw(&bodies, &view);
            for line in rim_lines(&d, &b) {
                let (drawn, _) = drawn_and_reach(&drawn_extents(&bodies, line, &view));
                assert!(
                    (drawn - 2.0 * r).abs() < 1e-9,
                    "phase {phase} view {dir:?}: {drawn} mm drawn of a {} mm line: {:?}",
                    2.0 * r,
                    line.spans
                );
            }
        }
    }
}

/// Ported from the pin (#19078, `an_edge_on_rim_hidden_in_part_keeps_its_gap`): a cylinder
/// (r 10, z 0 to 30) with a box in front of half its bottom rim, seen along -Y (the eye at
/// +Y). The box covers X from -20 to 0 at Z -5 to 5, so the rim is visible over X 0 to 10 and
/// hidden over X -10 to 0: one run each, meeting at X = 0, wherever the circle's seam falls.
#[test]
fn an_edge_on_rim_hidden_in_part_keeps_its_gap() {
    let doc = Document::default();
    let front = made::block(&at(p(-20.0, 15.0, -5.0)), [20.0, 10.0, 10.0].map(mm), &doc)
        .unwrap()
        .body;
    let view = View::new(v(0.0, -1.0, 0.0), v(0.0, 0.0, 1.0)).unwrap();
    for phase in EDGE_ON_PHASES {
        let c = cylinder_phased(10.0, 30.0, phase);
        let bodies = [(&c, Frame::WORLD), (&front, Frame::WORLD)];
        let d = draw(&bodies, &view);
        let bottom = rim_lines(&d, &c)
            .into_iter()
            .find(|l| point(&bodies, l, 0.0).z.abs() < 1e-9)
            .expect("the bottom rim is drawn");
        // each drawn run's X extent, by visibility
        let mut runs: Vec<(bool, f64, f64)> = Vec::new();
        for s in bottom.spans.iter().filter(|s| s.cover == Cover::Drawn) {
            let mut xs = vec![
                point(&bodies, bottom, s.t.min()).x,
                point(&bodies, bottom, s.t.max()).x,
            ];
            // the turns of x = 10 cos(t + phase) inside the span: x = +-10
            let mut k = ((s.t.min() + phase) / PI).ceil();
            while k * PI - phase < s.t.max() {
                xs.push(point(&bodies, bottom, k * PI - phase).x);
                k += 1.0;
            }
            let lo = xs.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            runs.push((s.visibility == Visibility::Visible, lo, hi));
        }
        let what = format!("phase {phase}: {runs:?} {:?}", bottom.spans);
        let visible: Vec<_> = runs.iter().filter(|r| r.0).collect();
        let hidden: Vec<_> = runs.iter().filter(|r| !r.0).collect();
        assert_eq!((visible.len(), hidden.len()), (1, 1), "{what}");
        let near = |x: f64, want: f64| (x - want).abs() < 1e-6;
        assert!(
            near(visible[0].1, 0.0) && near(visible[0].2, 10.0),
            "{what}"
        );
        assert!(near(hidden[0].1, -10.0) && near(hidden[0].2, 0.0), "{what}");
    }
}

/// PF8904: a quarter wall over an arc held as a rational curve, offset by 1 mm to either side, is
/// drawn like the same wall over a true circle's arc: as many lines, as many left open, seen and
/// hidden over the same lengths. Seen almost along the wall, where a rim passes behind it moves by
/// far more than the fitted walls differ.
#[test]
fn an_offset_wall_over_a_rational_arc_is_drawn_like_a_circle_s() {
    let res = Document::default().resolution();
    let half = 0.5_f64.sqrt();
    let rational = NurbsCurve::<3>::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[5.1, 0.3, 0.0], [5.1, 5.3, 0.0], [0.1, 5.3, 0.0]],
        Some(vec![1.0, half, 1.0]),
    )
    .unwrap();
    assert!(rational.numerators_off(0.0, 1.0) > 0.0);
    let circle = Circle::new(at(p(0.1, 0.3, 0.0)), mm(5.0), Sense::Forward).unwrap();
    let wall = |g: &Curve, range: (f64, f64), d: f64| -> Brep {
        let range = Extent1d::new(range.0, range.1).unwrap();
        let up = Extent1d::new(0.0, 10.0).unwrap();
        let e = Procedural::new(Extrusion::new(g, range, v(0.0, 0.0, 1.0), up).unwrap()).unwrap();
        let over = Extent2d::from_intervals(
            match e.domain().u {
                ParamDomain::Bounded(u) => u,
                _ => panic!("an open wall"),
            },
            up,
        );
        let base = Surface::Procedural(Arc::new(e));
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let o = Offset::new(base, mm(d), over, res.approx().mm(), budget, &stop).unwrap();
        let o = Procedural::new(o).unwrap();
        let net = o.net_over(&over).unwrap().0.clone();
        let s = Surface::Procedural(Arc::new(o));
        let loops = box_loops(&over).unwrap();
        iso_sheet(&s, &net, loops, true, budget, Document::default())
            .unwrap()
            .0
    };
    let lengths = |body: &Brep, d: Vec3| {
        let scene = [(body, Frame::WORLD)];
        let drawing = draw(&scene, &view(d));
        let r = Report::of(&drawing);
        let mut sums = [0.0; 2];
        for line in &drawing.lines {
            for s in &line.spans {
                let hidden = matches!(s.visibility, Visibility::Hidden { .. });
                let at = |i: i32| {
                    point(
                        &scene,
                        line,
                        s.t.min() + s.t.length() * f64::from(i) / 200.0,
                    )
                };
                sums[usize::from(hidden)] +=
                    (0..200).map(|i| at(i).distance(at(i + 1))).sum::<f64>();
            }
        }
        let known = (r.lines, r.uncertain, r.pending_total(), r.unsupported);
        (known, sums)
    };
    for d in [1.0, -1.0] {
        let ours = wall(&Curve::Nurbs(Arc::new(rational.clone())), (0.0, 1.0), d);
        let theirs = wall(&Curve::Circle(circle), (0.0, 0.5 * PI), d);
        for sight in common::views().into_iter().take(4) {
            let ((n, a), (m, b)) = (lengths(&ours, sight), lengths(&theirs, sight));
            println!("{d} {sight:?}: {n:?} {a:?} {m:?} {b:?}");
            assert_eq!(n.1, 0, "{d} {sight:?}");
            assert_eq!(n, m, "{d} {sight:?}");
            for k in 0..2 {
                assert!((a[k] - b[k]).abs() < 0.05, "{d} {sight:?}: {a:?} {b:?}");
            }
        }
    }
}
