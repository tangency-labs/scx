// Written for solidcorex. Apache-2.0.
//! A dome cut by a plane parallel to its seam's plane a hair off it (row `PF3941`): the unit
//! NURBS ball mapped by the axes (3, 0, 0), (0, 2, 0), (0, 0, 1.5) about (1, 2, 3), whose seam
//! is the half plane `y = 2`, `x > 1`, against a block whose face is the plane `y = 2 + 2d`
//! (`d` 1e-7 or -1e-7 of the unit ball). The section runs within 2e-7 mm of the seam, and of
//! the ball's knot line opposite it, all along them. Each crossing of a grid line that lay
//! within the window of a square's corner on the seam was taken at the corner, so the arcs
//! ended up to 2.6e-7 mm off the curve, missed half the bar, and the field trace split one
//! square more along the seam per assembly: union, cut and common ran without end. They now
//! build, the cut and the common splitting the dome's volume exactly (the pin builds all six,
//! valid, in under 0.4 s each).
//!
//! The section also passes both of the ball's poles 2e-7 mm off (row `PF3940`). Its traced
//! pcurve on the net swung half a turn in `u` within that hair of each pole, which Full read
//! as a sharp trim at the section's ends. A traced pcurve ending beside a net's pole is now
//! refitted, the fit holding the pole's `u` over the stretch where that keeps its feet on the
//! curve, and all three results are Full-clean.
//!
//! A plane `1e-9` past the seam (2e-9 mm) passes the poles closer still: the trace's chords
//! there shrink to `1e-9` mm, inside the check's inner pole zone, and Full refused the edge
//! (`CurveShape` `InnerPoles`). As the pin's `collapse_pole_spans` (#30534), such chords now
//! merge into their neighbours. The same holds for a sheared dome (the unit ball mapped by
//! the axes (2, 0, 0.2), (0.5, 1.5, 0), (0, 0.3, 1)) cut by the image of the plane `y = d`,
//! `d` 1e-9 or -1e-9: its trace ran pole to pole in 8041 points, from 4.5e-10 mm apart at a
//! pole, and the planar cap's edge was refused `InnerPoles` (row `PF3940`, item 2).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The ellipsoid with half-axes 3, 2 and 1.5 about (1, 2, 3), its seam on `y = 2`, `x > 1`.
fn dome() -> Brep {
    let doc = Document::default();
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let map = Affine::from_axes(
        Vec3::new(3.0, 0.0, 0.0),
        Vec3::new(0.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.5),
        Point3::new(1.0, 2.0, 3.0),
    );
    let mut d = unit.edit();
    d.transform(&map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A block 400 on a side over the plane `y = y0`, solid on the `+y` side.
fn above(y0: f64) -> Brep {
    let s = 400.0;
    made::block(
        &Frame::new(
            Point3::new(1.0 + s / 2.0, y0, 3.0 - s / 2.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap(),
        [Length::from_mm(s); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// Full's findings on `b`, none expected.
fn full(b: &Brep, what: &str) {
    let doc = Document::default();
    let (mut scratch, stop, s) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-8).unwrap()).with_about(Point3::ORIGIN);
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

/// The cut and the common split the dome at `y = 2 + 2d`: the cap past it, of the unit
/// ball's `pi (1 - d)^2 (2 + d) / 3` times the map's determinant 9, is the common. All three
/// are Full-clean.
fn splits(d: f64) {
    let dome = dome();
    let block = above(2.0 + 2.0 * d);
    let doc = Document::default();
    let s = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let [_, cut, common] =
        [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect].map(|op| {
            let body = boolean(&dome, &block, op, &mut cx)
                .unwrap_or_else(|e| panic!("{op:?} at {d}: {e}"))
                .body;
            full(&body, &format!("{op:?} at {d}"));
            volume(&body)
        });
    let whole = 9.0 * 4.0 * std::f64::consts::PI / 3.0;
    let cap = 9.0 * std::f64::consts::PI * (1.0 - d) * (1.0 - d) * (2.0 + d) / 3.0;
    assert!(
        (common - cap).abs() <= 1e-7 * whole,
        "common {common} against {cap} at {d}"
    );
    assert!(
        (cut + common - whole).abs() <= 1e-7 * whole,
        "cut {cut} and common {common} against {whole} at {d}"
    );
}

#[test]
fn a_plane_a_hair_past_a_domes_seam_cuts_it() {
    splits(1e-7);
}

#[test]
fn a_plane_a_hair_short_of_a_domes_seam_cuts_it() {
    splits(-1e-7);
}

#[test]
fn a_plane_a_billionth_past_a_domes_seam_passes_its_poles_cleanly() {
    splits(1e-9);
}

/// The unit ball mapped by the shear `SHEAR` (its columns the axes' images) about the origin.
const SHEAR: [[f64; 3]; 3] = [[2.0, 0.0, 0.2], [0.5, 1.5, 0.0], [0.0, 0.3, 1.0]];

/// The sheared dome cut by the image of the unit plane `y = d`, the block on its `+y` side:
/// all three results Full-clean, the common the cap's `pi (1 - d)^2 (2 + d) / 3` times the
/// shear's determinant and the cut the rest.
fn sheared_splits(d: f64) {
    let doc = Document::default();
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let [a, b, c] = SHEAR.map(|[x, y, z]| Vec3::new(x, y, z));
    let mut e = unit.edit();
    e.transform(&Affine::from_axes(a, b, c, Point3::ORIGIN), &doc)
        .unwrap();
    let dome = e.finish(&doc).unwrap().0;
    // The unit plane's normal (0, 1, 0) maps to b' = c x a (the inverse's row), through b d.
    let n = c.cross(a);
    let n = n * (1.0 / n.length());
    let x = n.cross(Vec3::new(1.0, 0.0, 0.0));
    let x = x * (1.0 / x.length());
    let y = n.cross(x);
    let s = 400.0;
    let at = Point3::ORIGIN + b * d - x * (s / 2.0) - y * (s / 2.0);
    let block = made::block(
        &Frame::new(at, n, x).unwrap(),
        [Length::from_mm(s); 3],
        &doc,
    )
    .unwrap()
    .body;
    let det = a.dot(b.cross(c)).abs();
    let s = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &s, &mut scratch, &stop, &NoTrace);
    let [_, cut, common] =
        [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect].map(|op| {
            let body = boolean(&dome, &block, op, &mut cx)
                .unwrap_or_else(|e| panic!("{op:?} at {d}: {e}"))
                .body;
            full(&body, &format!("sheared {op:?} at {d}"));
            volume(&body)
        });
    let whole = det * 4.0 * std::f64::consts::PI / 3.0;
    let cap = det * std::f64::consts::PI * (1.0 - d) * (1.0 - d) * (2.0 + d) / 3.0;
    assert!(
        (common - cap).abs() <= 1e-7 * whole,
        "common {common} against {cap} at {d}"
    );
    assert!(
        (cut + common - whole).abs() <= 1e-7 * whole,
        "cut {cut} and common {common} against {whole} at {d}"
    );
}

#[test]
fn a_plane_a_billionth_off_a_sheared_domes_seam_passes_its_poles_cleanly() {
    sheared_splits(1e-9);
    sheared_splits(-1e-9);
}

/// The unit ball mapped by the shear `TILT` (its columns the axes' images) about the origin:
/// its seam's equator point `(1, 0, 0)` goes to the first column.
const TILT: [[f64; 3]; 3] = [[2.0, 0.5, 0.0], [0.0, 1.5, 0.3], [0.2, 0.0, 1.0]];

/// A map of the dome sweep: its name, the axes' images (columns) and the centre.
type Map = (&'static str, [[f64; 3]; 3], [f64; 3]);

/// The maps of the dome sweep (`PF3943`).
fn sweep_maps() -> [Map; 5] {
    let (l, r) = (10.0, 10.0 / 2.25);
    let h = 0.5_f64.sqrt();
    let into = [0.0, -h * r, h * r];
    [
        (
            "tacked",
            [[l / 2.0, 0.0, 0.0], into, [0.0, h * r, h * r]],
            [45.0, -4.0, 0.0],
        ),
        (
            "tacked back",
            [[-l / 2.0, 0.0, 0.0], into, [0.0, -h * r, -h * r]],
            [45.0, -4.0, 0.0],
        ),
        (
            "diagonal",
            [[3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.5]],
            [1.0, 2.0, 3.0],
        ),
        (
            "mirrored",
            [[-3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.5]],
            [1.0, 2.0, 3.0],
        ),
        ("tilted", TILT, [0.0, 0.0, 0.0]),
    ]
}

/// A block over the image of the unit plane `x = 1 - 1e-9` grazing the dome at its seam's
/// equator point (row `PF3943`), on each map of the sweep: the cap past the plane is `2e-9`
/// mm deep and about `1e-4` across, and the seam cuts its rim into two chains, rim to rim of
/// the dome's net, which closes in `u` to its rounding (no period). The pin reads the two
/// pieces of one cap as one touch (`cap_centre_within_tolerance`), and so does the field
/// trace now: the net's rows closing within the coincidence join the chains into one loop,
/// proved no deeper than the coincidence. The union is the block and the dome touching at a
/// point, the cut the dome (its cap under the resolution gone), the common empty: the pin's
/// answers. Before, the union's tiny section failed Full as a sharp trim and the common was
/// refused as thinner than the resolution.
///
/// The cut is the dome as it was, its seam one edge again (row `PF4492`), as the pin's (one
/// face, one edge, two vertices on every map). The seam's two pieces, an ellipse whose
/// pcurves are the map's angle lines (no exact pcurve on the net), now keep those pcurves
/// run on once joined; the vertex at the touch stayed before (1/4/3).
#[test]
fn a_plane_grazing_a_domes_seam_touches_it() {
    for (name, a, c) in sweep_maps() {
        let dome = mapped(a, c);
        let [a, b, cc] = a.map(|[x, y, z]| Vec3::new(x, y, z));
        // The unit plane's normal (1, 0, 0) maps to b x c (the inverse's row), through a d.
        let d = 1.0 - 1e-9;
        let n = b.cross(cc);
        let n = n * (1.0 / n.length()) * a.dot(b.cross(cc)).signum();
        let side = if n.y.abs() < 0.9 {
            Vec3::new(0.0, 1.0, 0.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let x = n.cross(side);
        let x = x * (1.0 / x.length());
        let y = n.cross(x);
        let s = 400.0;
        let at = Point3::new(c[0], c[1], c[2]) + a * d - x * (s / 2.0) - y * (s / 2.0);
        let doc = Document::default();
        let block = made::block(
            &Frame::new(at, n, x).unwrap(),
            [Length::from_mm(s); 3],
            &doc,
        )
        .unwrap()
        .body;
        let ball = a.dot(b.cross(cc)).abs() * 4.0 * std::f64::consts::PI / 3.0;
        let st = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &st, &mut scratch, &stop, &NoTrace);
        let [union, cut, common] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
            .map(|op| {
                boolean(&dome, &block, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{name} {op:?}: {e}"))
                    .body
            });
        let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
        // The pin's 7 faces, 14 edges and 11 vertices (the block's, and the dome's seam cut
        // at the touch), with the three collapsed edges scx writes at the poles and the touch.
        assert_eq!(
            counts(&union),
            [7, 17, 11],
            "{name}: the union touches at one point"
        );
        // The pin's one face, one edge and two vertices, with the two collapsed edges scx
        // writes at the poles.
        assert_eq!(
            counts(&cut),
            [1, 3, 2],
            "{name}: the cut is the dome, its seam one edge"
        );
        for (body, what) in [(&union, "union"), (&cut, "cut")] {
            full(body, &format!("{name} {what}"));
        }
        assert_eq!(common.faces().count(), 0, "{name}: the common is empty");
        let v = volume(&cut);
        assert!(
            (v - ball).abs() <= 1e-7 * ball,
            "{name}: cut {v} against {ball}"
        );
        let both = s * s * s + ball;
        let v = volume(&union);
        assert!(
            (v - both).abs() <= 1e-7 * both,
            "{name}: union {v} against {both}"
        );
    }
}

/// The unit ball mapped by the axes `a` (columns) about `c`, as [`dome`] maps it.
fn mapped(a: [[f64; 3]; 3], c: [f64; 3]) -> Brep {
    let doc = Document::default();
    let unit = made::sphere(
        &Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    let [x, y, z] = a.map(|[p, q, r]| Vec3::new(p, q, r));
    let mut e = unit.edit();
    e.transform(
        &Affine::from_axes(x, y, z, Point3::new(c[0], c[1], c[2])),
        &doc,
    )
    .unwrap();
    e.finish(&doc).unwrap().0
}

/// The unit ball mapped by the axes `a` about `c`, and the rod whose wall passes `1e-9` inside its
/// seam's equator point.
fn grazed(a: [[f64; 3]; 3], c: [f64; 3]) -> (Brep, Brep) {
    let dome = mapped(a, c);
    let [x, y, z] = a.map(|[p, q, r]| Vec3::new(p, q, r));
    let axis = x * (1.0 / x.length());
    let rho = 0.25 * y.length().min(z.length());
    let y0 = (rho - 1e-9) / y.length();
    let through = Point3::new(c[0], c[1], c[2]) + y * y0;
    let side = if axis.y.abs() < 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let across = side.cross(axis);
    let height = 200.0;
    let doc = Document::default();
    let rod = made::cylinder(
        &Frame::new(
            through - axis * (height / 2.0),
            axis,
            across * (1.0 / across.length()),
        )
        .unwrap(),
        Length::from_mm(rho),
        Length::from_mm(height),
        &doc,
    )
    .unwrap()
    .body;
    (dome, rod)
}

/// A rod along the image of the unit ball's `x` axis whose wall passes `1e-9` inside the
/// seam's equator point, tangent there to the seam (row `PF3942`): the seam dips under the
/// wall by that hair for about `5e-5` either way, and stage 2 reads its two crossings as one
/// point. The section crosses the seam at the true crossings, `4.7e-5` from that point and
/// within its reach, where no point was made: the union, cut and common were refused (a
/// section ending at no merged point). The section now ends at the point, which records the
/// spread to its end, and all three build Full-clean, the pin's volumes (it builds all
/// three valid): the common the pin's `36.89806370850032` on the tacked dome, the cut and
/// the common splitting the dome, the union the rod and the cut.
#[test]
fn a_rod_grazing_a_domes_seam_cuts_it() {
    let (l, r) = (10.0, 10.0 / 2.25);
    let h = 0.5_f64.sqrt();
    let into = [0.0, -h * r, h * r];
    let maps = [
        (
            "tacked",
            [[l / 2.0, 0.0, 0.0], into, [0.0, h * r, h * r]],
            [45.0, -4.0, 0.0],
        ),
        (
            "tacked back",
            [[-l / 2.0, 0.0, 0.0], into, [0.0, -h * r, -h * r]],
            [45.0, -4.0, 0.0],
        ),
        (
            "diagonal",
            [[3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.5]],
            [1.0, 2.0, 3.0],
        ),
        (
            "mirrored",
            [[-3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.5]],
            [1.0, 2.0, 3.0],
        ),
    ];
    for (name, a, c) in maps {
        let (dome, rod) = grazed(a, c);
        let [x, y, z] = a.map(|[p, q, r]| Vec3::new(p, q, r));
        let rho = 0.25 * y.length().min(z.length());
        let height = 200.0;
        let doc = Document::default();
        let st = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &st, &mut scratch, &stop, &NoTrace);
        let [union, cut, common] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect]
            .map(|op| {
                let body = boolean(&dome, &rod, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{name} {op:?}: {e}"))
                    .body;
                full(&body, &format!("{name} {op:?}"));
                volume(&body)
            });
        let ball = x.dot(y.cross(z)).abs() * 4.0 * std::f64::consts::PI / 3.0;
        let bar = std::f64::consts::PI * rho * rho * height;
        assert!(
            (cut + common - ball).abs() <= 1e-7 * ball,
            "{name}: cut {cut} and common {common} against {ball}"
        );
        assert!(
            (union - cut - bar).abs() <= 1e-7 * (bar + ball),
            "{name}: union {union}, cut {cut}, rod {bar}"
        );
        if name == "tacked" {
            let pin = 36.898_063_708_500_32;
            assert!(
                (common - pin).abs() <= 1e-7 * pin,
                "{name}: common {common}"
            );
        }
    }
}

/// The cut of the rod out of the dome on budgets that end while the section's end beside the seam is
/// looked for: each says that it ran out, none that the section is loose. That search is the last charge of
/// budgets some 2,540 short of the least that is enough, and of a few only: so each one about there is tried.
#[test]
fn a_rod_grazing_a_domes_seam_short_of_budget_says_so() {
    let axes = [[3.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 1.5]];
    let (dome, rod) = grazed(axes, [1.0, 2.0, 3.0]);
    let (doc, stop) = (Document::default(), Stop::new());
    let cut = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&dome, &rod, BooleanOp::Subtract, &mut cx).map(|_| ())
    };
    let (mut short, mut enough) = (0, 1 << 20);
    assert!(cut(short).is_err() && cut(enough).is_ok());
    while enough - short > 1 {
        let mid = u64::midpoint(short, enough);
        if cut(mid).is_ok() {
            enough = mid;
        } else {
            short = mid;
        }
    }
    let wrong: Vec<_> = (enough - 2600..enough - 2480)
        .filter_map(|limit| match cut(limit) {
            Err(e) if e.kind() == ErrorKind::Exhausted => None,
            other => Some((limit, other)),
        })
        .collect();
    assert!(wrong.is_empty(), "short of {enough}: {wrong:?}");
}
