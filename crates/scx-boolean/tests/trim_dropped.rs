// Written for solidcorex. Apache-2.0.
//! [`trim_by_dropped_curves`] (`BO16b`) judged against closed forms: the kept regions' areas,
//! a pick on a cut refused, and what bounds nothing or lands nowhere refused. Ported as truths
//! from the pin's `tests/trim.rs` (`trim_by_dropped_curves`): the square cut out of a sheet,
//! a line across it, crossing lines and a chain that ends on another's line in either order,
//! a triangle with a line past its edge and the chains that bound nothing beside it, a floor
//! and wall where the wall stays whole, a cut that splits a shared edge, and the slot dropped
//! onto a half cylinder at two distances (its arcs' drops fitted, PF2963), and onto a
//! frustum against the pin's area (PF4267); refusals are tested here too.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{
    BooleanError, BooleanRefusal, Cut, DroppedRefusal, NoItems, Source, TrimRefusal,
    trim_by_dropped_curves,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind, deferred};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{block, cone};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// The segment from `a` to `b`.
fn line(a: [f64; 3], b: [f64; 3]) -> Cut {
    Cut::over(
        Curve::Line(Line::new(pt(a), pt(b) - pt(a)).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The closed polygon through `pts`.
fn polygon(pts: &[[f64; 3]]) -> Vec<Cut> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The square from `lo` to `hi` along x and y at height `z`.
fn square(lo: f64, hi: f64, z: f64) -> Vec<Cut> {
    polygon(&[[lo, lo, z], [hi, lo, z], [hi, hi, z], [lo, hi, z]])
}

fn circle(c: [f64; 3], r: f64) -> Cut {
    Cut::whole(Curve::Circle(
        Circle::new(
            frame(c, [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    ))
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn dropped(
    body: &Brep,
    chains: &[Vec<Cut>],
    keep: &[[f64; 3]],
) -> Result<Done<NoItems>, BooleanError> {
    let keep: Vec<Point3> = keep.iter().copied().map(pt).collect();
    run(|cx| trim_by_dropped_curves(body, chains, &keep, cx))
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            scx_mass::face_area(
                f,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// Kept area and face count, to 1e-9 relative.
fn kept(body: &Brep, chains: &[Vec<Cut>], keep: &[[f64; 3]], want: f64, faces: usize) {
    let done = dropped(body, chains, keep).unwrap();
    let got = area(&done.body);
    assert!(
        (got - want).abs() <= 1e-9 * want.max(1.0),
        "{keep:?}: area {got}, want {want}"
    );
    assert_eq!(done.body.faces().len(), faces, "{keep:?}: faces");
}

fn refusal(r: Result<Done<NoItems>, BooleanError>) -> DroppedRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Dropped(d))) => d,
        other => panic!(
            "not a dropped refusal: {:?}",
            other.map(|d| d.body.faces().len())
        ),
    }
}

fn trim_refusal(r: Result<Done<NoItems>, BooleanError>) -> TrimRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Trim(t))) => t,
        other => panic!(
            "not a trim refusal: {:?}",
            other.map(|d| d.body.faces().len())
        ),
    }
}

/// A sheet written by hand: faces with both sides in one shell of the outside, edges shared
/// where two faces name the same ends.
struct SheetDraft {
    draft: Draft,
    outside: ShellId,
    vertices: BTreeMap<[u64; 3], VertexId>,
    lines: BTreeMap<([u64; 3], [u64; 3]), EdgeId>,
    doc: Document,
}

impl SheetDraft {
    fn new() -> Self {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        Self {
            draft,
            outside,
            vertices: BTreeMap::new(),
            lines: BTreeMap::new(),
            doc: Document::default(),
        }
    }

    fn key(p: [f64; 3]) -> [u64; 3] {
        p.map(|x| ((x * 1e9).round() / 1e9 + 0.0).to_bits())
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        let k = Self::key(p);
        if let Some(&v) = self.vertices.get(&k) {
            return v;
        }
        let v = self.draft.add_vertex(VertexRecord::new(pt(p))).unwrap();
        self.vertices.insert(k, v);
        v
    }

    fn line(&mut self, p: [f64; 3], q: [f64; 3]) -> (EdgeId, Sense) {
        let (kp, kq) = (Self::key(p), Self::key(q));
        if let Some(&e) = self.lines.get(&(kq, kp)) {
            return (e, Sense::Reversed);
        }
        if let Some(&e) = self.lines.get(&(kp, kq)) {
            return (e, Sense::Forward);
        }
        let (a, b) = (self.vertex(p), self.vertex(q));
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(pt(p), pt(q) - pt(p)).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e = self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap();
        self.lines.insert((kp, kq), e);
        (e, Sense::Forward)
    }

    fn polygon(&mut self, corners: &[[f64; 3]], n: [f64; 3]) {
        let uses: Vec<(EdgeId, Sense)> = (0..corners.len())
            .map(|i| self.line(corners[i], corners[(i + 1) % corners.len()]))
            .collect();
        let surface = Surface::Plane(Plane::new(frame(corners[0], n)));
        let loops = self
            .draft
            .exact_loops(&surface, &[uses], &self.doc)
            .unwrap();
        self.draft
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
            .unwrap();
    }

    fn finish(self) -> Brep {
        self.draft.finish(&self.doc).unwrap().0
    }
}

fn polygons(polys: &[(&[[f64; 3]], [f64; 3])]) -> Brep {
    let mut s = SheetDraft::new();
    for &(c, n) in polys {
        s.polygon(c, n);
    }
    s.finish()
}

/// The square [0, 20]^2 at z = 0.
fn sheet() -> Brep {
    polygons(&[(
        &[
            [0.0, 0.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )])
}

/// The triangle (0, 0), (20, 0), (0, 20) at z = 0.
fn triangle() -> Brep {
    polygons(&[(
        &[[0.0, 0.0, 0.0], [20.0, 0.0, 0.0], [0.0, 20.0, 0.0]],
        [0.0, 0.0, 1.0],
    )])
}

/// The floor z = 0 over x, y in [0, 10] and the wall x = 0 over y in [0, 10], z in [0, 10],
/// meeting along the y axis.
fn floor_and_wall() -> Brep {
    polygons(&[
        (
            &[
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0, 10.0, 0.0],
                [0.0, 10.0, 0.0],
            ],
            [0.0, 0.0, 1.0],
        ),
        (
            &[
                [0.0, 0.0, 0.0],
                [0.0, 10.0, 0.0],
                [0.0, 10.0, 10.0],
                [0.0, 0.0, 10.0],
            ],
            [1.0, 0.0, 0.0],
        ),
    ])
}

/// A cylinder sheet of radius 10 about z from 0 to 40, as one face on a seam.
fn tube() -> Brep {
    let r = 10.0;
    let mut s = SheetDraft::new();
    let arc = |s: &mut SheetDraft, z: f64| {
        let a = s.vertex([r, 0.0, z]);
        let c = Circle::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(0.0, 2.0 * PI).unwrap(),
        };
        s.draft.add_edge(EdgeGeom::new(shape, [a, a])).unwrap()
    };
    let low = arc(&mut s, 0.0);
    let high = arc(&mut s, 40.0);
    let (seam, up) = s.line([r, 0.0, 0.0], [r, 0.0, 40.0]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let surface = Surface::Cylinder(cyl);
    let uses = vec![
        (low, Sense::Forward),
        (seam, up),
        (high, Sense::Reversed),
        (seam, up.reversed()),
    ];
    let loops = s.draft.exact_loops(&surface, &[uses], &s.doc).unwrap();
    s.draft
        .add_face(FaceRecord::new(surface, [s.outside, s.outside], loops))
        .unwrap();
    s.finish()
}

/// The half cylinder of radius 10 about z over y >= 0, from z = 0 to 40: a sheet of one face,
/// area 10 pi * 40 (the pin's `half_cylinder`, `solidcore-ops/tests/trim.rs`).
fn half_cylinder() -> Brep {
    let r = 10.0;
    let mut s = SheetDraft::new();
    let arc = |s: &mut SheetDraft, z: f64| {
        let (a, b) = (s.vertex([r, 0.0, z]), s.vertex([-r, 0.0, z]));
        let c = Circle::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(0.0, PI).unwrap(),
        };
        s.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
    };
    let low = arc(&mut s, 0.0);
    let high = arc(&mut s, 40.0);
    let left = s.line([-r, 0.0, 0.0], [-r, 0.0, 40.0]);
    let right = s.line([r, 0.0, 40.0], [r, 0.0, 0.0]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let surface = Surface::Cylinder(cyl);
    let uses = vec![(low, Sense::Forward), left, (high, Sense::Reversed), right];
    let loops = s.draft.exact_loops(&surface, &[uses], &s.doc).unwrap();
    s.draft
        .add_face(FaceRecord::new(surface, [s.outside, s.outside], loops))
        .unwrap();
    s.finish()
}

/// The slot of half width `a` drawn in the plane y = `d`, about the line x = 0: straight sides
/// from z = 12 to 28 and round ends about (0, d, 12) and (0, d, 28). One closed loop (the
/// pin's `slot`).
fn slot(a: f64, d: f64) -> Vec<Cut> {
    // counter-clockwise seen from +y towards the axis: angle 0 along +x
    let end = |z: f64, start: f64| {
        let f = Frame::new(pt([0.0, d, z]), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
        Cut::over(
            Curve::Circle(Circle::new(f, Length::from_mm(a), Sense::Forward).unwrap()),
            Extent1d::new(start, start + PI).unwrap(),
        )
    };
    vec![
        line([a, d, 12.0], [a, d, 28.0]),
        end(28.0, 0.0),
        line([-a, d, 28.0], [-a, d, 12.0]),
        end(12.0, PI),
    ]
}

/// The area the slot of [`slot`] (half width `a`, drawn at the distance `d` from the axis)
/// covers on a cylinder of radius `r` about z once dropped square onto it, in closed form (the
/// pin's `slot_area_on_cylinder`). A point (x, d, z) of the slot's plane has its foot at the
/// angle atan2(d, x), at the same height, so a width 2 w at one height lands on the arc
/// 2 r atan(w / d): the straight run, 16 * 2 r atan(a / d); the two round ends, whose integral
/// of atan(sqrt(a^2 - t^2) / d) over t from 0 to a is (pi / 2) (sqrt(a^2 + d^2) - d),
/// 2 pi r (sqrt(a^2 + d^2) - d) together.
fn slot_area_on_cylinder(r: f64, a: f64, d: f64) -> f64 {
    32.0 * r * (a / d).atan() + 2.0 * PI * r * (a.hypot(d) - d)
}

/// How far the kept area may stand from the closed form: the round ends' drops are fitted
/// within the approximation tolerance, and their pcurves within the zone of that, over a
/// length of no more than the ends' own 2 pi a (the drop scales widths by at most r / d < 1
/// and keeps heights). The pin's bound is its TOL * 2 pi a.
fn slot_bound(a: f64) -> f64 {
    let res = Document::default().resolution();
    (res.approx().mm() + res.zone().mm()) * 2.0 * PI * a
}

/// The pin's `a_slot_dropped_onto_a_half_cylinder_cuts_out_its_closed_form_area` (PF2963): a
/// slot of half width a = 3 drawn in the plane y = d = 20 and dropped square onto the half
/// cylinder of radius 10 about z. The straight sides drop onto rulings exactly; the round ends
/// are fitted. The piece inside is [`slot_area_on_cylinder`], 61.7033..., the piece outside the
/// rest of 10 pi * 40, each one face within [`slot_bound`]; both picked keep the whole wall in
/// two faces.
#[test]
fn a_slot_dropped_onto_a_half_cylinder_cuts_out_its_closed_form_area() {
    let (r, a, d) = (10.0_f64, 3.0_f64, 20.0_f64);
    let b = half_cylinder();
    let inside = slot_area_on_cylinder(r, a, d);
    let all = PI * r * 40.0;
    assert!((area(&b) - all).abs() <= 1e-9 * all, "{}", area(&b));
    let bound = slot_bound(a);
    // the foot of the slot's middle, and a point of the wall well outside the slot
    let (middle, beside) = ([0.0, r, 20.0], [r, 0.0, 20.0]);
    let chains = [slot(a, d)];
    let kept = dropped(&b, &chains, &[middle]).unwrap();
    assert_eq!(kept.body.faces().len(), 1, "inside: one face");
    let got = area(&kept.body);
    assert!(
        (got - inside).abs() < bound,
        "inside {got} against {inside}"
    );
    let rest = dropped(&b, &chains, &[beside]).unwrap();
    assert_eq!(rest.body.faces().len(), 1, "outside: one face");
    let got = area(&rest.body);
    assert!(
        (got - (all - inside)).abs() < bound,
        "outside {got} against {}",
        all - inside
    );
    let both = dropped(&b, &chains, &[middle, beside]).unwrap();
    assert_eq!(both.body.faces().len(), 2, "both: two faces");
    let got = area(&both.body);
    assert!((got - all).abs() <= 1e-9 * all, "both {got}");
    assert_eq!(b.faces().len(), 1, "the half cylinder stays as it was");
}

/// The pin's `a_slot_drawn_farther_away_drops_onto_a_narrower_piece`: the drop is square to
/// the surface, not along the sketch's normal, so the same slot drawn at d = 40 lands on the
/// narrower [`slot_area_on_cylinder`], 31.0138..., where a projection along y would land on
/// the same piece as at d = 20.
#[test]
fn a_slot_drawn_farther_away_drops_onto_a_narrower_piece() {
    let (r, a, d) = (10.0_f64, 3.0_f64, 40.0_f64);
    let inside = slot_area_on_cylinder(r, a, d);
    let kept = dropped(&half_cylinder(), &[slot(a, d)], &[[0.0, r, 20.0]]).unwrap();
    let got = area(&kept.body);
    assert!(
        (got - inside).abs() < slot_bound(a),
        "inside {got} against {inside}"
    );
}

/// PF4267: the slot of [`slot`] (half width 3, drawn at y = 20) dropped square onto the wall
/// of a frustum about z, radius 10 at z = 0 to 6 at z = 40 (the pin's `make_cone`): the wall's
/// foot is closed (`fit_drop`'s cone), where main refused `NeedsFitter`. The pin's
/// `trim_by_dropped_curves` keeps `PIN_SLOT_ON_FRUSTUM` inside (`make_cone([0; 3], 10, 6, 40)`,
/// tolerance 1e-6, the kept body's area); here the piece inside is one face within
/// [`slot_bound`] of it, and the rest (the wall's other piece with both caps) the body's area
/// less it.
#[test]
fn a_slot_dropped_onto_a_frustum_cuts_out_the_pins_area() {
    let doc = Document::default();
    let b = cone(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [10.0, 6.0].map(Length::from_mm),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    let all = area(&b);
    let chains = [slot(3.0, 20.0)];
    let bound = slot_bound(3.0);
    let inside = dropped(&b, &chains, &[[0.0, 8.0, 20.0]]).unwrap();
    assert_eq!(inside.body.faces().len(), 1, "inside: one face");
    let got = area(&inside.body);
    assert!(
        (got - PIN_SLOT_ON_FRUSTUM).abs() < bound,
        "inside {got} against the pin's {PIN_SLOT_ON_FRUSTUM}"
    );
    let rest = dropped(&b, &chains, &[[0.0, -8.0, 20.0]]).unwrap();
    assert_eq!(
        rest.body.faces().len(),
        3,
        "outside: the wall's piece and both caps"
    );
    let left = area(&rest.body);
    assert!(
        (left - (all - got)).abs() < bound,
        "outside {left} against {}",
        all - got
    );
}

/// The frustum with its wall's cone rewritten as its NURBS image over the face's uv box, in
/// the same uv.
fn nurbs_frustum(doc: Document) -> Brep {
    let b = cone(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [10.0, 6.0].map(Length::from_mm),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    let swaps: Vec<_> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(|f| {
            let over = f.uv_box().unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    assert_eq!(swaps.len(), 1, "one wall");
    let mut draft = b.into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF4267 (Owed `DropTrace`): onto a NURBS face, with no closed foot, the drop is the pin's
/// march, in every mode (a pending kind). The slot on the frustum's NURBS image keeps the
/// pin's area inside (the same wall), and the result is marked Sampled owing `DropTrace`.
#[test]
fn a_slot_dropped_onto_a_nurbs_frustum_is_marched() {
    let doc = Document::default();
    let b = nurbs_frustum(doc);
    let all = area(&b);
    let chains = [slot(3.0, 20.0)];
    let bound = slot_bound(3.0);
    let under = |proofs: Proofs, at: [f64; 3]| {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        trim_by_dropped_curves(&b, &chains, &[pt(at)], &mut cx)
    };
    for proofs in [Proofs::Prove, Proofs::Defer] {
        let done = under(proofs, [0.0, 8.0, 20.0]).unwrap();
        let got = area(&done.body);
        assert!(
            (got - PIN_SLOT_ON_FRUSTUM).abs() < bound,
            "{proofs:?}: {got}"
        );
        let kinds: Vec<WarningKind> = done.report.warnings.iter().map(|w| w.kind).collect();
        assert!(
            kinds.contains(&WarningKind::Sampled {
                owed: Owed::DropTrace
            }),
            "{proofs:?}: {kinds:?}"
        );
    }
    let inside = under(Proofs::Sample, [0.0, 8.0, 20.0]).unwrap();
    assert_eq!(inside.body.faces().len(), 1, "inside: one face");
    let got = area(&inside.body);
    assert!(
        (got - PIN_SLOT_ON_FRUSTUM).abs() < bound,
        "inside {got} against the pin's {PIN_SLOT_ON_FRUSTUM}"
    );
    let kinds: Vec<WarningKind> = inside.report.warnings.iter().map(|w| w.kind).collect();
    assert!(
        kinds.contains(&WarningKind::Sampled {
            owed: Owed::DropTrace
        }),
        "{kinds:?}"
    );
    let rest = under(Proofs::Sample, [0.0, -8.0, 20.0]).unwrap();
    assert_eq!(
        rest.body.faces().len(),
        3,
        "outside: the wall's piece and both caps"
    );
    let left = area(&rest.body);
    assert!(
        (left - (all - got)).abs() < bound,
        "outside {left} against {}",
        all - got
    );
}

/// SD356: under `Proofs::Defer` (and `Sample`) the fitted ends' spans are estimated, not
/// proved (`fit_drop` through `fit_within_under`): the slot on the frustum keeps the pin's
/// area as under Prove, and the result lists the deferral (`Owed::FitWithin`, once); under
/// Prove it lists none.
#[test]
fn a_deferred_drop_is_noted_on_the_result() {
    let doc = Document::default();
    let b = cone(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [10.0, 6.0].map(Length::from_mm),
        Length::from_mm(40.0),
        &doc,
    )
    .unwrap()
    .body;
    let chains = [slot(3.0, 20.0)];
    let keep = [pt([0.0, 8.0, 20.0])];
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = trim_by_dropped_curves(&b, &chains, &keep, &mut cx).unwrap();
        let got = area(&done.body);
        assert!(
            (got - PIN_SLOT_ON_FRUSTUM).abs() < slot_bound(3.0),
            "{proofs:?}: {got}"
        );
        let owed: Vec<Owed> = deferred(&done.body).into_iter().map(|(_, o)| o).collect();
        match proofs {
            Proofs::Prove => assert!(owed.is_empty(), "{owed:?}"),
            Proofs::Defer => assert_eq!(owed, vec![Owed::FitWithin]),
            // Sample also samples the imprint's pcurve gaps (its own fork).
            Proofs::Sample => assert!(owed.contains(&Owed::FitWithin), "{owed:?}"),
        }
    }
}

/// The pin's area inside the slot on the frustum (module docs of
/// [`a_slot_dropped_onto_a_frustum_cuts_out_the_pins_area`]).
const PIN_SLOT_ON_FRUSTUM: f64 = 49.851_394_370_527;

/// A closed curve cuts a sheet in two: inside 100 and outside 300; both picked keep 400 in two
/// faces.
#[test]
fn a_closed_chain_cuts_a_sheet_in_two() {
    let b = sheet();
    let chains = [square(5.0, 15.0, 5.0)];
    kept(&b, &chains, &[[10.0, 10.0, 0.0]], 100.0, 1);
    kept(&b, &chains, &[[1.0, 1.0, 0.0]], 300.0, 1);
    kept(&b, &chains, &[[10.0, 10.0, 0.0], [1.0, 1.0, 0.0]], 400.0, 2);
    assert_eq!(b.faces().len(), 1, "the sheet is as it was");
}

/// A whole circle: the disc `pi r^2` and the rest.
#[test]
fn a_circle_cuts_a_disc_out_of_a_sheet() {
    let b = sheet();
    let chains = [vec![circle([10.0, 10.0, 7.0], 4.0)]];
    kept(&b, &chains, &[[10.0, 10.0, 0.0]], 16.0 * PI, 1);
    kept(&b, &chains, &[[1.0, 1.0, 0.0]], 400.0 - 16.0 * PI, 1);
}

/// A line past the sheet on both sides halves it.
#[test]
fn a_line_across_a_sheet_halves_it() {
    let b = sheet();
    let chains = [vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])]];
    kept(&b, &chains, &[[10.0, 3.0, 0.0]], 200.0, 1);
    kept(&b, &chains, &[[10.0, 17.0, 0.0]], 200.0, 1);
}

/// Two crossing lines, each a chain: four squares of 100; two picks keep two.
#[test]
fn crossing_chains_part_every_region() {
    let b = sheet();
    let chains = [
        vec![line([10.0, -5.0, 5.0], [10.0, 25.0, 5.0])],
        vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])],
    ];
    for p in [
        [5.0, 5.0, 0.0],
        [15.0, 5.0, 0.0],
        [15.0, 15.0, 0.0],
        [5.0, 15.0, 0.0],
    ] {
        kept(&b, &chains, &[p], 100.0, 1);
    }
    kept(&b, &chains, &[[5.0, 5.0, 0.0], [15.0, 15.0, 0.0]], 200.0, 2);
}

/// A chain that ends on another chain's line cuts with it, whichever is listed first: the lower
/// half 200 and the upper pieces 100 each.
#[test]
fn a_chain_that_ends_on_another_chains_line_cuts_in_either_order() {
    let b = sheet();
    let across = vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])];
    let up = vec![line([10.0, 10.0, 5.0], [10.0, 25.0, 5.0])];
    for chains in [[across.clone(), up.clone()], [up, across]] {
        for (p, want) in [
            ([5.0, 5.0, 0.0], 200.0),
            ([5.0, 15.0, 0.0], 100.0),
            ([15.0, 15.0, 0.0], 100.0),
        ] {
            kept(&b, &chains, &[p], want, 1);
        }
    }
}

/// The drop is cut where the face ends, not at its box: the line y = 5 across the triangle
/// leaves the strip 87.5 below and 112.5 above.
#[test]
fn a_line_past_a_triangles_edge_is_cut_at_the_edge() {
    let b = triangle();
    let chains = [vec![line([-5.0, 5.0, 5.0], [25.0, 5.0, 5.0])]];
    kept(&b, &chains, &[[2.0, 1.0, 0.0]], 87.5, 1);
    kept(&b, &chains, &[[2.0, 9.0, 0.0]], 112.5, 1);
}

/// A chain that bounds nothing is refused beside one that cuts, in either order: one off the
/// triangle but in its box, one that ends inside it.
#[test]
fn a_chain_that_bounds_nothing_is_refused_beside_one_that_cuts() {
    let b = triangle();
    let across = vec![line([-5.0, 5.0, 5.0], [25.0, 5.0, 5.0])];
    let off_the_face = vec![line([12.0, 12.0, 5.0], [15.0, 12.0, 5.0])];
    let slit = vec![line([2.0, 8.0, 5.0], [4.0, 8.0, 5.0])];
    let keep = [[2.0, 1.0, 0.0]];
    for stray in [off_the_face, slit] {
        for (chains, at) in [
            ([across.clone(), stray.clone()], 1),
            ([stray.clone(), across.clone()], 0),
        ] {
            assert_eq!(
                refusal(dropped(&b, &chains, &keep)),
                DroppedRefusal::DoesNotCut(at)
            );
        }
    }
    assert_eq!(b.faces().len(), 1, "the triangle is as it was");
}

/// The floor's square drops onto the wall as a segment that bounds nothing, so the wall stays
/// whole: the square's inside 16, or the floor round it (84) with the whole wall (100).
#[test]
fn a_face_the_chain_bounds_nothing_on_stays_whole() {
    let b = floor_and_wall();
    let chains = [polygon(&[
        [3.0, 3.0, 5.0],
        [7.0, 3.0, 5.0],
        [7.0, 7.0, 5.0],
        [3.0, 7.0, 5.0],
    ])];
    kept(&b, &chains, &[[5.0, 5.0, 0.0]], 16.0, 1);
    kept(&b, &chains, &[[0.0, 5.0, 8.0]], 184.0, 2);
}

/// A cut that ends on an edge two faces share splits it, and both pieces still join the faces:
/// the floor in two halves of 50 and the wall, one region.
#[test]
fn a_cut_that_splits_a_shared_edge_leaves_its_faces_joined() {
    let b = floor_and_wall();
    let chains = [vec![line([-5.0, 5.0, 5.0], [15.0, 5.0, 5.0])]];
    for p in [[5.0, 2.0, 0.0], [5.0, 8.0, 0.0], [0.0, 5.0, 8.0]] {
        kept(&b, &chains, &[p], 200.0, 3);
    }
}

/// A disc dropped onto the top of a unit cube also lands on its bottom. Picking the top disc
/// keeps `pi r^2`; picking the top round it keeps the other five faces and the top less its
/// disc, less the bottom's disc, which is a region of its own: `6 - 2 pi r^2` in six faces.
#[test]
fn a_disc_over_a_cube_cuts_its_top_and_its_bottom() {
    let doc = Document::default();
    let b = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [1.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let r = 0.3;
    let chains = [vec![circle([0.5, 0.5, 3.0], r)]];
    let disc = PI * r * r;
    kept(&b, &chains, &[[0.5, 0.5, 1.0]], disc, 1);
    kept(&b, &chains, &[[0.5, 0.5, 0.0]], disc, 1);
    kept(&b, &chains, &[[0.1, 0.1, 1.0]], 6.0 - 2.0 * disc, 6);
    kept(
        &b,
        &chains,
        &[[0.5, 0.5, 1.0], [0.1, 0.1, 1.0]],
        6.0 - disc,
        7,
    );
}

/// A square over a cube lands on the top and the bottom as itself and on the sides as a
/// segment bounding nothing: the inside of the top is its area, 0.25.
#[test]
fn a_square_over_a_cube_keeps_its_area() {
    let doc = Document::default();
    let b = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        [1.0; 3].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let chains = [square(0.25, 0.75, 3.0)];
    kept(&b, &chains, &[[0.5, 0.5, 1.0]], 0.25, 1);
    kept(&b, &chains, &[[0.1, 0.1, 1.0]], 6.0 - 0.5, 6);
}

/// What is refused: no chain, an empty one, a line with no interval, no point, a point not
/// finite, a curve beside the body, a point on a cut, two chains sharing a stretch.
#[test]
fn what_cannot_be_dropped_or_picked_is_refused() {
    let b = sheet();
    let inner = square(5.0, 15.0, 5.0);
    let on = [10.0, 10.0, 0.0];
    let none: [Vec<Cut>; 0] = [];
    assert_eq!(refusal(dropped(&b, &none, &[on])), DroppedRefusal::NoChains);
    assert_eq!(
        refusal(dropped(&b, &[inner.clone(), vec![]], &[on])),
        DroppedRefusal::EmptyChain(1)
    );
    let whole = Cut::whole(Curve::Line(
        Line::new(pt([0.0, 10.0, 5.0]), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    assert_eq!(
        refusal(dropped(&b, &[vec![whole]], &[on])),
        DroppedRefusal::Unbounded(Source { chain: 0, curve: 0 })
    );
    assert_eq!(
        trim_refusal(dropped(&b, std::slice::from_ref(&inner), &[])),
        TrimRefusal::NoPicks
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[on, [f64::NAN, 0.0, 0.0]]
        )),
        TrimRefusal::NotFinite(1)
    );
    let off = vec![line([30.0, 30.0, 5.0], [40.0, 30.0, 5.0])];
    assert_eq!(
        refusal(dropped(&b, &[inner.clone(), off], &[on])),
        DroppedRefusal::LandsNowhere(Source { chain: 1, curve: 0 })
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[[5.0, 10.0, 0.0]]
        )),
        TrimRefusal::AmbiguousPick(0)
    );
    assert_eq!(
        trim_refusal(dropped(
            &b,
            std::slice::from_ref(&inner),
            &[on, [10.0, 15.0, 0.0]]
        )),
        TrimRefusal::AmbiguousPick(1)
    );
    let slit = vec![line([5.0, 10.0, 5.0], [15.0, 10.0, 5.0])];
    assert_eq!(
        refusal(dropped(&b, &[slit], &[on])),
        DroppedRefusal::DoesNotCut(0)
    );
    let twice = [
        vec![line([-5.0, 10.0, 5.0], [25.0, 10.0, 5.0])],
        vec![line([-5.0, 10.0, 6.0], [25.0, 10.0, 6.0])],
    ];
    assert_eq!(
        refusal(dropped(&b, &twice, &[on])),
        DroppedRefusal::Overlap([Source { chain: 0, curve: 0 }, Source { chain: 1, curve: 0 }])
    );
    assert_eq!(b.faces().len(), 1, "the sheet is as it was");
}

/// Curved faces: a circle about the axis drops (in closed form) to a loop round the wall
/// across its seam that parts it into two bands, each kept by its own pick (the pin's answer,
/// 400 pi each); a tilted ring's drop is fitted (PF2963) to a closed loop round the wall that
/// parts it the same way (PF2978; the pin's 400 pi per pick, by the wall's symmetry about the
/// ring's centre); a line in a plane through the axis drops onto a ruling that, a
/// slit with both ends inside the wall and clear of its edges, bounds nothing (taken by its
/// box before the imprint), and a curve at other heights than the wall's is not on it.
#[test]
fn a_cylinder_is_read_only_as_far_as_its_drop() {
    let b = tube();
    let ring = [vec![circle([0.0, 0.0, 20.0], 12.0)]];
    for pick in [[10.0, 0.0, 10.0], [10.0, 0.0, 30.0]] {
        let kept = dropped(&b, &ring, &[pick]).unwrap();
        assert_eq!(kept.body.faces().len(), 1);
        let band = 400.0 * PI;
        assert!(
            (area(&kept.body) - band).abs() <= 1e-9 * band,
            "{}",
            area(&kept.body)
        );
    }
    let tilted = Cut::whole(Curve::Circle(
        Circle::new(
            frame([0.0, 0.0, 20.0], [0.1, 0.0, 1.0]),
            Length::from_mm(12.0),
            Sense::Forward,
        )
        .unwrap(),
    ));
    for pick in [[10.0, 0.0, 10.0], [10.0, 0.0, 30.0]] {
        let kept = dropped(&b, &[vec![tilted.clone()]], &[pick]).unwrap();
        assert_eq!(kept.body.faces().len(), 1);
        let band = 400.0 * PI;
        assert!(
            (area(&kept.body) - band).abs() <= 1e-6 * band,
            "{}",
            area(&kept.body)
        );
    }
    let ruling = [vec![line([0.0, 20.0, 12.0], [0.0, 20.0, 28.0])]];
    assert_eq!(
        refusal(dropped(&b, &ruling, &[[0.0, 10.0, 20.0]])),
        DroppedRefusal::DoesNotCut(0)
    );
    let high = [vec![circle([0.0, 0.0, 90.0], 12.0)]];
    assert_eq!(
        refusal(dropped(&b, &high, &[[10.0, 0.0, 10.0]])),
        DroppedRefusal::LandsNowhere(Source { chain: 0, curve: 0 })
    );
}

/// Two rulings part the tube's wall (radius 10, height 40) into two strips; the strip across
/// the wall's seam is one region, its two faces joined along the seam, which is no cut line
/// (PF2978; before, the seam parted it and a pick kept a quarter, 628.3). Rulings a quarter
/// turn either side of the seam keep half the wall, `400 pi`, from either strip; rulings at 1
/// and 2 rad keep `400 (2 pi - 1)` from the strip across the seam. The pin keeps the same.
#[test]
fn a_strip_across_a_walls_seam_is_one_region() {
    let b = tube();
    let ruling = |a: f64| {
        let (c, s) = (20.0 * fmath::cos(a), 20.0 * fmath::sin(a));
        vec![line([c, s, 0.0], [c, s, 40.0])]
    };
    let quarters = [ruling(0.5 * PI), ruling(1.5 * PI)];
    let near_seam = [10.0 * fmath::cos(0.3), 10.0 * fmath::sin(0.3), 20.0];
    kept(&b, &quarters, &[near_seam], 400.0 * PI, 2);
    kept(&b, &quarters, &[[-10.0, 0.0, 20.0]], 400.0 * PI, 1);
    let apart = [ruling(1.0), ruling(2.0)];
    kept(
        &b,
        &apart,
        &[[-10.0, 0.0, 20.0]],
        400.0 * (2.0 * PI - 1.0),
        2,
    );
    kept(&b, &apart, &[[0.0, 10.0, 20.0]], 400.0, 1);
}

/// The same ask gives the same faces and work; the cut lines name the body's face, and the
/// kept faces come from it.
#[test]
fn the_same_ask_gives_the_same_answer() {
    let b = sheet();
    let chains = [square(5.0, 15.0, 5.0)];
    let one = dropped(&b, &chains, &[[10.0, 10.0, 0.0]]).unwrap();
    let two = dropped(&b, &chains, &[[10.0, 10.0, 0.0]]).unwrap();
    assert_eq!(one.report.work, two.report.work);
    assert_eq!(one.body.faces().len(), two.body.faces().len());
    assert!(!one.changes.faces.is_empty());
    assert!(one.report.work > 0);
}

/// SolidCraft's `several_curves_cut_regions` (`crates/kernel-solidcore/src/surface_trim.rs`,
/// PF3018 batch B9): a `10 x 10` square cut by two lines sketched 5 above it at `x = 3` and
/// `x = 7` (running past it), dropped onto it. A side of one curve is no answer for two, so a
/// point picks each region: the middle strip keeps 40 as one face, the two outer strips 60 as
/// two.
#[test]
fn several_curves_cut_regions() {
    let sq = polygons(&[(
        &[
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let lines = vec![
        vec![line([3.0, -5.0, 5.0], [3.0, 15.0, 5.0])],
        vec![line([7.0, -5.0, 5.0], [7.0, 15.0, 5.0])],
    ];
    kept(&sq, &lines, &[[5.0, 5.0, 0.0]], 40.0, 1);
    kept(&sq, &lines, &[[1.0, 5.0, 0.0], [9.0, 5.0, 0.0]], 60.0, 2);
}

/// What a surface match does with the notches and holes of the face it rebuilds (solidcore
/// #34649, `a_match_keeps_the_notches_in_the_sides_it_rebuilds` and `a_match_keeps_a_notch_and_a_hole`):
/// each notch, a chain from a side of the rebuilt face back to it, and each hole are dropped on it
/// in one cut and the piece beside the kept side stays. The 25 x 20 plate less notches of 4 x 4
/// and 2 x 3 in two sides and a hole of radius 3: 500 - 16 - 6 - 9 pi, one face of 12 straight
/// edges and the hole's.
#[test]
fn notches_and_a_hole_are_cut_into_a_rebuilt_plate() {
    let plate = polygons(&[(
        &[
            [0.0, 0.0, 0.0],
            [25.0, 0.0, 0.0],
            [25.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let run_of = |p: [[f64; 3]; 4]| p.windows(2).map(|w| line(w[0], w[1])).collect::<Vec<_>>();
    // Drawn 1 mm off the plate, which the drop does not mind.
    let low = run_of([
        [8.0, 0.0, 1.0],
        [8.0, 4.0, 1.0],
        [12.0, 4.0, 1.0],
        [12.0, 0.0, 1.0],
    ]);
    let high = run_of([
        [5.0, 20.0, 1.0],
        [5.0, 17.0, 1.0],
        [3.0, 17.0, 1.0],
        [3.0, 20.0, 1.0],
    ]);
    let chains = [low, high, vec![circle([10.0, 10.0, 1.0], 3.0)]];
    let keep = [[0.0, 10.0, 0.0]];
    kept(&plate, &chains, &keep, 500.0 - 16.0 - 6.0 - 9.0 * PI, 1);
    let done = dropped(&plate, &chains, &keep).unwrap();
    let face = done.body.faces().next().unwrap();
    assert_eq!((face.loops().len(), done.body.edges().len()), (2, 13));
}

/// A notch 0.4 radians wide and 5 high in the lower rim of a half cylinder of radius 10, drawn on
/// it: 400 pi less 10 * 0.4 * 5.
#[test]
fn a_notch_is_cut_into_the_rim_of_a_half_cylinder() {
    let at = |t: f64, z: f64| [10.0 * fmath::cos(t), 10.0 * fmath::sin(t), z];
    let (a, b) = (1.4, 1.8);
    let top = Circle::new(
        frame([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let chain = vec![
        line(at(a, 0.0), at(a, 5.0)),
        Cut::over(Curve::Circle(top), Extent1d::new(a, b).unwrap()),
        line(at(b, 5.0), at(b, 0.0)),
    ];
    let keep = [at(0.2, 20.0)];
    kept(&half_cylinder(), &[chain], &keep, 400.0 * PI - 20.0, 1);
}
