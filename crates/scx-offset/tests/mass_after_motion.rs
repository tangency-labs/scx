// Written for solidcorex. Apache-2.0.
//! Rigid copies of Boolean differences with a trim close to a pole or a rim (#825).
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_make::{block, cone, cylinder, sphere};
use scx_mass::{Mass, MassError, MassSpec, Placement, RelAccuracy, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

fn cut(a: &Brep, b: &Brep, doc: Document) -> Brep {
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn measure(b: &Brep, spec: &MassSpec) -> (Mass, u64) {
    let mut budget = Budget::new(1 << 30);
    let m = mass(b, spec, &mut Scratch::new(), &mut budget, &Stop::new()).unwrap();
    (m, budget.used())
}

fn motions() -> [Affine; 3] {
    let x = Vec3::new(0.6, 0.8, 0.0);
    let y = Vec3::new(-0.224, 0.168, 0.96);
    let z = Vec3::new(0.768, -0.576, 0.28);
    let far = Point3::new(1e5, -2e5, 5e4);
    [
        Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, far),
        Affine::from_axes(x, y, z, Point3::ORIGIN),
        Affine::from_axes(x, y, z, far),
    ]
}

fn moved(b: &Brep, a: &Affine, doc: Document) -> Brep {
    let mut draft = b.edit();
    draft.transform(a, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// How far apart two faces may stand that are each stored at `far`: some last places of it.
fn stored(a: &Affine) -> f64 {
    8.0 * f64::EPSILON * a.translation_part().length()
}

/// `open` is the area over which a face off its place moves the volume.
fn copies(b: &Brep, doc: Document, exact: f64, open: f64) -> Mass {
    let acc = RelAccuracy::new(1e-9).unwrap();
    let spec = MassSpec::new(acc);
    let (own, work) = measure(b, &spec);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    assert!(matches!(
        mass(b, &spec, &mut scratch, &mut Budget::new(0), &stop),
        Err(MassError::Exhausted { .. })
    ));
    stop.set();
    assert!(matches!(
        mass(b, &spec, &mut scratch, &mut Budget::new(work), &stop),
        Err(MassError::Cancelled)
    ));
    let settings = Settings::new()
        .with_budget(1 << 30)
        .with_proofs(Proofs::Sample);
    let mut failures = Vec::new();
    for a in motions() {
        let copy = moved(b, &a, doc);
        let (m, used) = measure(&copy, &spec);
        let at = Placement::between(b, &copy, &a).unwrap();
        let kept = own.placed(&at, acc);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = check(&copy, &mut cx, Scope::Full).unwrap();
        let v = volume(&copy, acc, &mut scratch, &mut Budget::new(1 << 30), &stop).unwrap();
        let good = m.volume > 0.0
            && (v.value - exact).abs() <= v.error
            && (v.value - m.volume).abs() <= m.error.volume + v.error
            && (m.volume - own.volume).abs() <= own.error.volume
            && (m.volume - exact).abs() <= m.error.volume
            && m.error.volume <= 2.0 * own.error.volume + stored(&a) * open
            && (stored(&a) == 0.0 || m.error.volume > own.error.volume)
            && kept.is_some_and(|p| {
                p.volume == own.volume && p.error.volume <= 2.0 * own.error.volume
            })
            && full.is_clean();
        if !good {
            failures.push(format!(
                "{at:?} kept={} work={used} V={} +/- {} {v:?} {:?} {:?}",
                kept.is_some(),
                m.volume,
                m.error.volume,
                full.list,
                full.undecided
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "expected {exact}, source {own:?} work={work}, faces {:?}, edges {:?}\n{}",
        b.faces().map(scx_brep::Face::surface).collect::<Vec<_>>(),
        b.edges().map(|e| (e.id(), e.shape())).collect::<Vec<_>>(),
        failures.join("\n")
    );
    own
}

#[test]
fn the_ring_left_at_the_base_of_a_cone() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    for k in [1000.0, 1.0] {
        let (r, h) = (30.0 * k, 40.0 * k);
        let bore = r - 2e-5;
        let outer = cone(&up(0.0, 0.0, 0.0), [mm(r), mm(0.0)], mm(h), &mut cx).unwrap();
        let tool = cylinder(&up(0.0, 0.0, -0.25 * h), mm(bore), mm(1.5 * h), &mut cx).unwrap();
        // Integrate 2 pi x h (1 - x/r) from the stored bore radius to r.
        let g = r - bore;
        let exact = PI * h * g * g * (1.0 - 2.0 * g / (3.0 * r));
        let m = copies(
            &cut(&outer.body, &tool.body, doc),
            doc,
            exact,
            4.0 * PI * r * g,
        );
        // At height w u the section is an annulus of width g (1 - u).
        // Integrate its area, and pi (outer^4 - inner^4) / 4 for each
        // transverse second moment. Factor out g before evaluating.
        let w = h * g / r;
        let b = bore;
        let scale = PI * w * g;
        let z = w * (b / 3.0 + g / 12.0) / (b + g / 3.0);
        let zz = scale * w * w * (b / 6.0 + g / 30.0) - exact * z * z;
        let xx = 0.25 * scale * (2.0 * b * b * r + g * g * (b + g / 5.0));
        let c = m.centroid().unwrap();
        assert!((c.z - z).abs() <= 1e-9 * w, "{c:?} vs {z}");
        let i = m.inertia().unwrap();
        assert!((i.zz - 2.0 * xx).abs() <= 1e-9 * i.zz);
        for transverse in [i.xx, i.yy] {
            assert!((transverse - (xx + zz)).abs() <= 1e-9 * transverse);
        }
    }
}

#[test]
fn the_notch_beside_a_pole() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    for r in [1e4, 10.0] {
        let ball = sphere(&up(0.0, 0.0, 0.0), mm(r), &mut cx).unwrap();
        for g in [2e-5, -2e-5] {
            let at = up(0.0, g, -2.0 * r);
            let sizes = [2.0 * r, 2.0 * r - g, 4.0 * r].map(mm);
            let tool = block(&at, sizes, &mut cx).unwrap();
            // Three quarters of the ball plus the signed integral of half-discs.
            let exact = PI * (r * r * r + 0.5 * g * (r * r - g * g / 3.0));
            copies(
                &cut(&ball.body, &tool.body, doc),
                doc,
                exact,
                8.0 * PI * r * r,
            );
        }
    }
}

/// Centroidal inertia of a rectangular plate less a through hole. Resolve the tensor
/// along the three moved principal axes, independently of the mass transform.
#[test]
fn the_bored_plate_keeps_its_principal_moments() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    let plate = block(&Frame::WORLD, [40.0, 30.0, 8.0].map(mm), &mut cx).unwrap();
    let drill = cylinder(&up(20.0, 15.0, -1.0), mm(5.0), mm(10.0), &mut cx).unwrap();
    let b = cut(&plate.body, &drill.body, doc);
    let acc = RelAccuracy::new(1e-9).unwrap();
    let spec = MassSpec::new(acc);
    let (own, _) = measure(&b, &spec);
    let hole = 200.0 * PI;
    let v = 9600.0 - hole;
    let transverse = hole * (3.0 * 25.0 + 64.0) / 12.0;
    let moments = [
        800.0 * (900.0 + 64.0) - transverse,
        800.0 * (1600.0 + 64.0) - transverse,
        800.0 * (1600.0 + 900.0) - hole * 12.5,
    ];
    for a in motions() {
        let copy = moved(&b, &a, doc);
        let at = Placement::between(&b, &copy, &a).unwrap();
        let centre = a.apply(Point3::new(20.0, 15.0, 4.0));
        let direct = measure(&copy, &spec).0;
        let local = measure(&copy, &spec.with_about(centre)).0;
        let kept = own.placed_for_inertia(&at, acc).unwrap();
        for m in [direct, local, kept] {
            assert!((m.volume - v).abs() <= m.error.volume);
            assert!((m.area - (3520.0 + 30.0 * PI)).abs() <= m.error.area);
            assert!(m.centroid().unwrap().distance(centre) < 1e-9);
            let i = m.inertia().unwrap();
            let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
            for (u, expected) in axes.into_iter().zip(moments) {
                let actual = Vec3::new(
                    i.xx * u.x + i.xy * u.y + i.zx * u.z,
                    i.xy * u.x + i.yy * u.y + i.yz * u.z,
                    i.zx * u.x + i.yz * u.y + i.zz * u.z,
                );
                assert!((actual - u * expected).length() <= acc.get() * expected);
            }
        }
        assert!(own.placed(&at, RelAccuracy::new(1e-16).unwrap()).is_none());
    }
}

/// The countersink's cone is known by its mouth, far narrower than the body, and the cap stands
/// off the ball's axis: neither the mouth nor the ball's middle is the patch's own size or place.
#[test]
fn a_patch_is_read_at_its_own_size_and_place() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let own = up(0.0, 0.0, 0.0);
    let (r, h, mouth) = (20.0, 30.0, 1e-4);
    let round = cylinder(&own, mm(r), mm(h), &mut cx).unwrap();
    let sink = cone(&own, [mm(mouth), mm(30.0)], mm(h), &mut cx).unwrap();
    // The two meet at the height w. Integrate pi (r^2 - q^2), q from the mouth to r.
    let w = h * (r - mouth) / (30.0 - mouth);
    let exact = PI * w * (r * r - (r * r + r * mouth + mouth * mouth) / 3.0);
    let (m, work) = measure(&cut(&round.body, &sink.body, doc), &spec);
    assert!((m.volume - exact).abs() <= 1e-13 * exact, "{m:?} {exact}");
    assert!(work < 40_000, "{work}");

    let (r, s) = (1e4, 1.0);
    let ball = sphere(&own, mm(r), &mut cx).unwrap();
    let rest = block(
        &up(-2.0 * r, -2.0 * r, -2.0 * r),
        [3.0 * r - s, 4.0 * r, 4.0 * r].map(mm),
        &mut cx,
    );
    let cap = cut(&ball.body, &rest.unwrap().body, doc);
    let exact = PI * s * s * (r - s / 3.0);
    // Integrate pi q^4 / 4 with q^2 = t (2 r - t), t the depth under the top.
    let across = PI / 4.0 * (s * s * s) * (4.0 * r * r / 3.0 - r * s + s * s / 5.0);
    let along = PI * (s * s * s) * (2.0 * r / 3.0 - s / 4.0);
    let deep = PI * (s * s * s * s) * (r / 2.0 - s / 5.0);
    let mean = along / exact;
    let (m, _) = measure(&cap, &spec);
    assert!((m.volume - exact).abs() <= m.error.volume, "{m:?} {exact}");
    let i = m.inertia().unwrap();
    assert!((i.xx - 2.0 * across).abs() <= 1e-9 * i.xx, "{i:?} {across}");
    let side = across + deep - exact * mean * mean;
    for (t, u) in [(i.yy, side), (i.zz, side)] {
        assert!((t - u).abs() <= 1e-9 * u, "{t} {u}");
    }
}

/// A body made far out is stored to the rounding there: what its faces miss each other by is in
/// the stated error, though each patch is read in its own frame.
#[test]
fn a_ring_made_far_out_states_where_it_is_stored() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (r, h, bore) = (0.3, 0.4, 0.3 - 2e-5);
    let g = r - bore;
    let exact = PI * h * g * g * (1.0 - 2.0 * g / (3.0 * r));
    for a in motions() {
        let at = |z: f64| Frame::new(a.apply(Point3::new(0.0, 0.0, z)), a.z_axis(), a.x_axis());
        let outer = cone(&at(0.0).unwrap(), [mm(r), mm(0.0)], mm(h), &mut cx).unwrap();
        let tool = cylinder(&at(-0.1).unwrap(), mm(bore), mm(0.6), &mut cx).unwrap();
        let (m, _) = measure(&cut(&outer.body, &tool.body, doc), &spec);
        let off = (m.volume - exact).abs();
        assert!(off <= m.error.volume, "{a:?} {off} {m:?}");
        assert!(m.error.volume <= 1e-3 * exact, "{a:?} {m:?}");
    }
}

/// A copy is given the source's mass for its own motion and no other: a map farther off than the
/// accuracy allows, a mirror, a scaling and another body's copy have none.
#[test]
fn a_copy_placed_by_another_motion_has_no_mass_from_its_source() {
    let doc = Document::default();
    let mut kit = PlainCx::new();
    let mut cx = kit.cx(&doc);
    let acc = RelAccuracy::new(1e-9).unwrap();
    let ball = sphere(&up(0.0, 0.0, 0.0), mm(10.0), &mut cx).unwrap();
    let mut make = |g: f64| {
        let at = up(0.0, g, -20.0);
        let tool = block(&at, [mm(20.0), mm(20.0 - g), mm(40.0)], &mut cx).unwrap();
        cut(&ball.body, &tool.body, doc)
    };
    let (b, other) = (make(3.0), make(3.0 + 1e-6));
    let (own, _) = measure(&b, &MassSpec::new(acc));
    let from = |copy: &Brep, a: &Affine| {
        Placement::between(&b, copy, a).and_then(|at| own.placed(&at, acc))
    };
    for a in motions() {
        let copy = moved(&b, &a, doc);
        let (x, y, z, o) = (a.x_axis(), a.y_axis(), a.z_axis(), a.translation_part());
        let at = |x, y, z, o: Vec3| Affine::from_axes(x, y, z, Point3::ORIGIN + o);
        let true_centre = a.apply(own.centroid().unwrap());
        // The reach is some 17 mm: a slip of 1e-9 mm is allowed, and in the errors; 1e-7 is not.
        let slip = |d: f64| at(x, y, z, o + x * d);
        let near = from(&copy, &slip(1e-9)).unwrap();
        let c = near.centroid().unwrap();
        let allowed = near.error.first.length() / near.volume;
        assert!(c.distance(true_centre) <= allowed, "{a:?} {near:?}");
        assert!(allowed >= 1e-9, "{a:?} {near:?}");
        assert!(from(&copy, &slip(1e-7)).is_none(), "{a:?}");
        let turned = at(x + y * 1e-7, y - x * 1e-7, z, o);
        assert!(from(&copy, &turned).is_none(), "{a:?}");
        assert!(from(&copy, &at(x, y, -z, o)).is_none(), "{a:?}");
        let k = 1.0 + 1e-8;
        assert!(from(&copy, &at(x * k, y * k, z * k, o)).is_none(), "{a:?}");
        assert!(from(&moved(&other, &a, doc), &a).is_none(), "{a:?}");
    }
}
