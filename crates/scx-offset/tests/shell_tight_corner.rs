// Written for solidcorex. Apache-2.0.
//! Parts with tight corners (row PF971, the pin's
//! `tight_corner_filleted_parts_shell_in_both_directions`, research 88 "offset-gaps port
//! slice 5 as built"): a 40 x 20 x 20 box with its upright edges rounded 2 and then its top
//! edges 5, so each top corner is the ball of 2 rolled along the crease of the 5 rounds, a rational
//! patch closing to a pole (the tight corner, PF102 and PF7558), and the #17346 pocket (the box less a 20 x 10 x 10 cut, its
//! upright edges 2 and its floor's edges 5). A shell reads their rounds first: the rails
//! running into a patch's pole are proved tangent (`scx_surface::seam_angle`'s cones cut
//! along the collapsed side), where they ran the budget out before.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{Recognised, identify};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Route, offset_sheets, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::tight_corner::holds;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            // The nearest of 1000 points along it: `q` lies on one edge (the pin's pick).
            let d = (0..=1000)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 1000.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-2, "no edge at {q:?}");
    best.1.unwrap()
}

fn round(body: &Brep, at: &[[f64; 3]], r: f64) -> Brep {
    let asks = [BlendAsk {
        edges: at.iter().map(|&q| edge_at(body, q)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| scx_blend::blend_with(body, &asks, &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The convex rounded box.
fn convex() -> Brep {
    let b = block([0.0; 3], [40.0, 20.0, 20.0]);
    let b = round(
        &b,
        &[
            [0.0, 0.0, 10.0],
            [40.0, 0.0, 10.0],
            [40.0, 20.0, 10.0],
            [0.0, 20.0, 10.0],
        ],
        2.0,
    );
    let d = 2.0 * (1.0 - 0.5_f64.sqrt());
    round(
        &b,
        &[
            [20.0, 0.0, 20.0],
            [40.0, 10.0, 20.0],
            [20.0, 20.0, 20.0],
            [0.0, 10.0, 20.0],
            [d, d, 20.0],
            [40.0 - d, d, 20.0],
            [40.0 - d, 20.0 - d, 20.0],
            [d, 20.0 - d, 20.0],
        ],
        5.0,
    )
}

/// The #17346 concave pocket.
fn concave() -> Brep {
    let outer = block([0.0; 3], [40.0, 20.0, 20.0]);
    let cut = block([10.0, 0.0, 10.0], [20.0, 10.0, 10.0]);
    let b = with_cx(|cx| boolean(&outer, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let b = round(&b, &[[10.0, 10.0, 15.0], [30.0, 10.0, 15.0]], 2.0);
    let d = 2.0 * (1.0 - 0.5_f64.sqrt());
    round(
        &b,
        &[
            [10.0, 5.0, 10.0],
            [20.0, 10.0, 10.0],
            [30.0, 5.0, 10.0],
            [10.0 + d, 10.0 - d, 10.0],
            [30.0 - d, 10.0 - d, 10.0],
        ],
        5.0,
    )
}

/// Each patch reads as a round in a chain with the cylinder its rails run along, within a
/// budget the unproved rails ran out of (2e7 units over one face before).
#[test]
fn a_tight_corner_patch_reads_as_a_round() {
    for (b, chains) in [(convex(), 4), (concave(), 2)] {
        let mut found = 0;
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            let d = Document::default();
            let settings = Settings::new().with_budget(5_000_000);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
            let Ok(Recognised::Found(chain)) = identify(&b, f.id(), &mut cx) else {
                panic!("{:?} is not read as a round", f.id());
            };
            assert!(chain.faces().contains(&f.id()));
            assert!(chain.faces().len() >= 2, "{:?}", chain.faces());
            found += 1;
        }
        assert_eq!(found, chains);
    }
}

fn accuracy() -> RelAccuracy {
    RelAccuracy::new(1e-10).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    volume(b, accuracy(), &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

fn surface_area(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    area(b, accuracy(), &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The plane face the part stands on.
fn bottom(b: &Brep) -> FaceId {
    let f: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| u.start().point().z.abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(f.len(), 1);
    f[0]
}

/// The part shelled by `t` (inward where negative), open at its bottom: a solid, and its
/// volume.
fn wall(b: &Brep, t: f64) -> f64 {
    let open = bottom(b);
    let s = with_cx(|cx| shell(b, &[open], mm(t), Join::Extend, cx))
        .unwrap_or_else(|e| panic!("shell {t}: {e:?}"))
        .body;
    let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "shell {t}");
    // Each offset tight-corner patch runs tangent to the cylinder beside it along their
    // edge; against the strips of that cylinder below the edge's tube band the patch's
    // valley floors along the edge, within the tolerance of the whole cylinder but not of
    // the strip, are proved off it (row PF2850): no pair is left undecided.
    let found = with_cx(|cx| scx_check::faces_cross(&s, cx)).unwrap();
    assert!(
        found.undecided.is_empty(),
        "shell {t}: {:?}",
        found.undecided
    );
    assert!(found.list.is_empty(), "shell {t}: {:?}", found.list);
    vol(&s)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The pin's `tight_corner_filleted_parts_shell_in_both_directions`: both parts shelled 1 in
/// and out, open at the bottom, are solids whose walls are the rounded boxes' own volumes with
/// every radius moved by the wall, the corners too: the offset of the band a ball of 2 leaves is
/// the band of the ball of 1 or 3 on the same way (row `PF7558`; the pin's patch is no ball's, so
/// its walls are within 1e-4 of these forms only). The two walls' mean is the closed form of the
/// Steiner formula with the Gauss-Bonnet term (`A + 6 - 2 pi / 3` for the pocket, `A + 2 pi / 3`
/// for the box, `A` the closed part's area).
#[test]
fn tight_corner_parts_shell_in_both_directions() {
    let quarter = 1.0 - 0.25 * PI;
    let v_concave = |lx: f64, ly: f64, lz: f64, px: f64, py: f64, pz: f64, r: f64, big: f64| {
        let base = lx * ly * lz - px * py * pz + 2.0 * pz * quarter * r * r;
        let straight = (px + 2.0 * py - 4.0 * big) * quarter * big * big;
        let corners = 2.0 * holds(big, r, PI / 2.0);
        base + straight + corners
    };
    let vk0 = v_concave(40.0, 20.0, 20.0, 20.0, 10.0, 10.0, 2.0, 5.0);
    let vk = [
        vk0 - v_concave(38.0, 18.0, 19.0, 22.0, 10.0, 10.0, 3.0, 6.0),
        v_concave(42.0, 22.0, 21.0, 18.0, 10.0, 10.0, 1.0, 4.0) - vk0,
    ];
    let v_convex = |lx: f64, ly: f64, lz: f64, r: f64, big: f64| {
        let base = lx * ly * lz - 4.0 * lz * quarter * r * r;
        let straight = (2.0 * (lx + ly) - 8.0 * big) * quarter * big * big;
        let corners = 4.0 * holds(big, r, PI / 2.0);
        base - straight - corners
    };
    let vc0 = v_convex(40.0, 20.0, 20.0, 2.0, 5.0);
    let vc = [
        vc0 - v_convex(38.0, 18.0, 19.0, 1.0, 4.0),
        v_convex(42.0, 22.0, 21.0, 3.0, 6.0) - vc0,
    ];

    let pocket = concave();
    let whole = vol(&pocket);
    let kw = [wall(&pocket, -1.0), wall(&pocket, 1.0)];
    for (w, v) in kw.iter().zip(vk) {
        assert!(0.0 < *w && *w < whole);
        assert!(rel(*w, v) < 1e-7, "{w} against {v}");
    }
    let steiner = surface_area(&pocket) - 40.0 * 20.0 + 6.0 - (2.0 / 3.0) * PI;
    let mean = 0.5 * (kw[0] + kw[1]);
    assert!(rel(mean, steiner) < 1e-6, "{mean} against {steiner}");

    let rounded = convex();
    let whole = vol(&rounded);
    let cw = [wall(&rounded, -1.0), wall(&rounded, 1.0)];
    for (w, v) in cw.iter().zip(vc) {
        assert!(0.0 < *w && *w < whole);
        assert!(rel(*w, v) < 1e-7, "{w} against {v}");
    }
    let floor = 40.0 * 20.0 - 4.0 * quarter * 4.0;
    let steiner = surface_area(&rounded) - floor + (2.0 / 3.0) * PI;
    let mean = 0.5 * (cw[0] + cw[1]);
    assert!(rel(mean, steiner) < 1e-6, "{mean} against {steiner}");
}

/// The pin's `tight_corner_face_offsets_in_both_directions`: a tight-corner patch copied out
/// at 0 is the same patch on both parts, an open sheet that checks clean. Offset across its
/// pole (at -0.5 and 0.5) the patch is a defined offset whose edges are the certified fits of
/// their images (row PF1107, the pin's `offset_surface_rail`): each sheet checks clean, the
/// two areas bracket the copy's, each reads back from its record clean and with its area,
/// and the concave part at -0.5 matches the convex one at 0.5 and the other way round (the
/// same patch, its normal turned).
#[test]
fn tight_corner_face_offsets_in_both_directions() {
    let mut base = Vec::new();
    let mut offsets = Vec::new();
    for b in [concave(), convex()] {
        let patch = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap()
            .id();
        let sheet = |d: f64| with_cx(|cx| offset_sheets(&b, &[(patch, mm(d))], 0.01, cx));
        let made = sheet(0.0).unwrap();
        assert!(!made.closed);
        let body = made.done.body;
        let found = with_cx(|cx| scx_check::check(&body, cx, Scope::Import).unwrap());
        assert_eq!(found.class, Class::Sheet);
        assert!(found.list.is_empty(), "{:?}", found.list);
        let at0 = surface_area(&body);
        assert!(at0 > 1.0, "{at0}");
        base.push(at0);
        let mut pair = [0.0; 2];
        for (k, d) in [-0.5, 0.5].into_iter().enumerate() {
            let made = sheet(d).unwrap_or_else(|e| panic!("offset {d}: {e}"));
            assert!(!made.closed);
            assert_eq!(made.faces[0].offset.offset.route, Route::Defined);
            let body = made.done.body;
            let found = with_cx(|cx| scx_check::check(&body, cx, Scope::Import).unwrap());
            assert_eq!(found.class, Class::Sheet, "offset {d}");
            assert!(found.list.is_empty(), "offset {d}: {:?}", found.list);
            let a = surface_area(&body);
            assert!(a > 0.5, "offset {d}: {a}");
            // The pin's read-back: the sheet's record reads back clean and with its area.
            let bytes = scx_record::encode(&body).unwrap();
            let back =
                scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
                    .unwrap_or_else(|e| panic!("offset {d}: read back {e}"));
            let found = with_cx(|cx| scx_check::check(&back, cx, Scope::Import).unwrap());
            assert!(
                found.list.is_empty(),
                "offset {d} read back: {:?}",
                found.list
            );
            assert!(rel(surface_area(&back), a) < 1e-6, "offset {d} read back");
            pair[k] = a;
        }
        assert!(
            pair[0] != pair[1] && (pair[0] - at0) * (pair[1] - at0) < 0.0,
            "{pair:?} against {at0}"
        );
        offsets.push(pair);
    }
    assert!(rel(base[0], base[1]) < 1e-7, "{base:?}");
    let [[k_in, k_out], [c_in, c_out]] = [offsets[0], offsets[1]];
    assert!(
        rel(k_in, c_out) < 1e-6,
        "concave(-0.5) {k_in} against convex(0.5) {c_out}"
    );
    assert!(
        rel(k_out, c_in) < 1e-6,
        "concave(0.5) {k_out} against convex(-0.5) {c_in}"
    );
}

/// The block (uprights of 2, top of 5) shelled inward: by 1.5 the corners inside are the ball of
/// 0.5, which the pin's patch folds before (row `PF7558`). By 2 the ball comes to nothing and by
/// more there is none: the corner is the top rounds' crease, never a face with no area. A wall
/// next to that or past it is refused, or the body with the uprights sharp.
#[test]
fn a_wall_near_the_corner_s_radius_is_right_or_refused() {
    let quarter = 1.0 - 0.25 * PI;
    let rounded = convex();
    let whole = vol(&rounded);
    let open = bottom(&rounded);
    for (t, builds) in [(1.5, true), (1.99, false), (2.0, false), (2.5, false)] {
        let (r, big) = ((2.0_f64 - t).max(0.0), 5.0 - t);
        let (x, y, z) = (40.0 - 2.0 * t, 20.0 - 2.0 * t, 20.0 - t);
        let inside = x * y * z
            - 4.0 * z * quarter * r * r
            - (2.0 * (x + y) - 8.0 * big) * quarter * big * big
            - 4.0 * holds(big, r, PI / 2.0);
        with_cx(|cx| {
            let made = shell(&rounded, &[open], mm(-t), Join::Extend, cx);
            assert!(made.is_ok() || !builds, "{t}: {:?}", made.err());
            let Ok(made) = made else { return };
            let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
            assert!(found.is_clean(), "{t}: {:?}", found.list);
            let (got, want) = (vol(&made.body), whole - inside);
            assert!(rel(got, want) < 1e-7, "{t}: {got} against {want}");
        });
    }
}
