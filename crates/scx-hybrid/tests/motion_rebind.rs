// Written for solidcorex. Apache-2.0.
//! A rotor turns in a synthetic section of the motor saddle (SCX #172).
use scx_brep::{Document, op::PlainCx};
use scx_field::{Error, Field, Graph, GraphBuilder, Node};
use scx_field_eval::Evaluator;
use scx_hybrid::{
    Registry, Solid,
    native::BrepSolid,
    sweep::motion::{BallPath, Motion, Outcome, Pose, Rates, Reason, Report, ToolBall},
};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Frame,
    interval::Ivl,
    trig::Trig,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;
use std::f64::consts::TAU;

const ROTOR: u64 = 7;
const Y: f64 = -2.7;
const MM: fn(f64) -> Length = Length::from_mm;

// A short extrusion gives strict interior witnesses on either side of the
// section. The bore and the lower half of the stock stay fixed.
fn saddle() -> Result<Graph, Error> {
    let mut b = GraphBuilder::new();
    let stock = b.push(Node::Box {
        center: [0., Y, -3.],
        half: [6., 0.0625, 3.],
    })?;
    let x = b.x()?;
    let z = b.z()?;
    let radial = b.radial(x, z)?;
    let radius = b.constant(4.5)?;
    let bore = b.sub(radial, radius)?;
    let root = b.push(Node::Difference(stock, bore))?;
    b.finish(root)
}

fn mount(registry: &mut Registry, revision: u64, eccentricity: f64) -> Result<Solid, Error> {
    let frame =
        Frame::new(Point3::new(eccentricity, -5., 0.), Vec3::Y, Vec3::X).ok_or(Error::Invalid)?;
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(1_000_000);
    let rotor = scx_make::cylinder(&frame, MM(4.25), MM(10.), &mut plain.cx(&doc))
        .map_err(|_| Error::Defect)?;
    registry.insert_brep(ROTOR, revision, BrepSolid::metered_only(rotor.body)?)
}

// One positive turn about Y. Enclose both the angle and the basis used
// to move the off-axis centre.
struct Turn;
impl Motion for Turn {
    fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
        let angle = Ivl::new(TAU.next_down(), TAU.next_up()).mul_ulp(Ivl::from(t));
        let (s, c) = angle.sin_cos();
        let mid = |x: Ivl| x.lo.midpoint(x.hi);
        let origin = Point3::new(0., Y, -0.2);
        let frame = Frame::new(
            origin,
            Vec3::new(mid(s), 0., mid(c)),
            Vec3::new(mid(c), 0., -mid(s)),
        )
        .ok_or(Error::Invalid)?;
        let zero = Ivl::from(0.);
        Pose::enclosing(
            frame,
            origin.to_array().map(Ivl::from),
            [[c, zero, -s], [zero, Ivl::from(1.), zero], [s, zero, c]],
        )
    }

    fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
        Ok(Rates {
            translation: 0.,
            rotation: TAU.next_up(),
        })
    }
}

fn sweep(
    rotor: &Solid,
    registry: &Registry,
    target: &dyn Field,
    [start, end]: [f64; 2],
    spans: usize,
) -> Result<Report, Error> {
    let &[Node::External { id, revision }] = rotor.graph().nodes.as_slice() else {
        return Err(Error::Defect);
    };
    let body = registry.brep(id, revision)?.body();
    // The inscribed ball has exactly the cylinder's disk at mid-height.
    // Every other slice of the ball is smaller and the saddle is prismatic.
    let wall = body
        .faces()
        .find_map(|face| match face.surface() {
            Surface::Cylinder(wall) => Some(wall),
            _ => None,
        })
        .ok_or(Error::Defect)?;
    let offset = Vec3::new(wall.frame().origin().x, 0., 0.);
    let ball = ToolBall::new(offset, wall.radius())?;
    let domain = Extent1d::new(start, end).ok_or(Error::Invalid)?;
    BallPath::new(&[ball], &Turn, domain, spans)?.against_field(
        target,
        MM(0.005),
        250_000,
        &mut Budget::new(20_000_000),
        &Stop::new(),
    )
}

// Independently query the bound native cylinder in its own coordinates.
fn distance(rotor: &dyn Field, t: f64, x: f64, z: f64) -> Result<f64, Error> {
    let mut budget = Budget::new(1_000_000);
    let stop = Stop::new();
    let pose = Turn.pose(t, &mut budget, &stop)?;
    let local = pose.frame.to_local(Point3::new(x, Y, z));
    rotor.sample_with(local.to_array(), &mut budget, &stop)
}

#[test]
fn three_clear_poses_miss_the_quarter_turn_witness() -> Result<(), Error> {
    let mut registry = Registry::new();
    let rotor = mount(&mut registry, 1, 0.1)?;
    let native = rotor.bind(&registry)?;
    let graph = saddle()?;
    let target = Evaluator::new(&graph, None)?;

    // The nearest points of the bore lie along (+/-1, -2) in XZ.
    let u = 4.5 / 5_f64.sqrt();
    for (t, x) in [(0., u), (0.5, -u), (1., u)] {
        assert!(target.sample([x, Y, -2. * u])?.abs() < 1e-10);
        let gap = distance(&native, t, x, -2. * u)?;
        assert!((gap - 0.026_393_202_25).abs() < 1e-10, "{gap}");
        assert_eq!(
            sweep(&rotor, &registry, &target, [t, t], 1)?.outcome,
            Outcome::Separated
        );
    }

    // The expanded cover reaches material, but the midpoint ball does not.
    let coarse = sweep(&rotor, &registry, &target, [0., 1.], 1)?;
    assert!(matches!(
        coarse.outcome,
        Outcome::Unresolved {
            reason: Reason::Field,
            ..
        }
    ));
    let full = sweep(&rotor, &registry, &target, [0., 1.], 3)?;
    let Outcome::Overlap {
        at,
        ball: 0,
        witness: Some(cell),
    } = full.outcome
    else {
        return Err(Error::Defect);
    };
    assert_eq!(at, 0.25);
    assert!(target.bounds(cell)?.hi < 0.);
    // Project the reported witness onto the common section and check it
    // against both solids. The lowest rotor point itself is on its boundary.
    let [lo_x, _, lo_z] = cell.min;
    let [hi_x, _, hi_z] = cell.max;
    let (x, z) = (lo_x.midpoint(hi_x), lo_z.midpoint(hi_z));
    assert!(target.sample([x, Y, z])? < 0.);
    assert!(distance(&native, at, x, z)? < 0.);
    // Bracket the boundary outside the native coincidence band.
    assert!(distance(&native, at, 0., -4.5495)? < 0.);
    assert!(distance(&native, at, 0., -4.5505)? > 0.);
    assert!((distance(&native, at, 0., -4.5)? + 0.05).abs() < 1e-10);
    assert!((target.sample([0., Y, -4.55])? + 0.05).abs() < 1e-10);
    Ok(())
}

// Reports carry no revision. Retain the source graph with the result and
// require it to bind before the host can reuse that result.
struct Saved {
    rotor: Solid,
    report: Report,
}

impl Saved {
    fn run(rotor: Solid, registry: &Registry, target: &dyn Field) -> Result<Self, Error> {
        let report = sweep(&rotor, registry, target, [0., 1.], 3)?;
        Ok(Self { rotor, report })
    }

    fn current(&self, registry: &Registry) -> Result<Report, Error> {
        self.rotor.bind(registry)?;
        Ok(self.report)
    }
}

#[test]
fn rebinding_invalidates_both_interference_and_clearance() -> Result<(), Error> {
    let graph = saddle()?;
    let target = Evaluator::new(&graph, None)?;
    let mut registry = Registry::new();
    let shaft = mount(&mut registry, 1, 0.1)?;
    let saved = Solid::reopen(&shaft.graph().to_bytes()?)?;
    let hit = Saved::run(saved, &registry, &target)?;
    assert!(matches!(
        hit.current(&registry)?.outcome,
        Outcome::Overlap {
            witness: Some(_),
            ..
        }
    ));

    let centred = mount(&mut registry, 2, 0.)?;
    assert_eq!(hit.current(&registry), Err(Error::Missing));
    assert_eq!(
        sweep(&hit.rotor, &registry, &target, [0., 1.], 3),
        Err(Error::Missing)
    );
    let next = hit.rotor.rebind(&registry, ROTOR, 1, 2)?;
    assert_eq!(next, centred);
    let clear = Saved::run(next, &registry, &target)?;
    assert_eq!(clear.current(&registry)?.outcome, Outcome::Separated);
    // With no eccentricity the nearest point stays on the negative Z ray.
    let native = clear.rotor.bind(&registry)?;
    for t in [0., 0.25, 0.5, 0.75, 1.] {
        let gap = distance(&native, t, 0., -4.5)?;
        assert!((gap - 0.05).abs() < 1e-10, "{gap}");
    }

    let restored = mount(&mut registry, 3, 0.1)?;
    assert_eq!(clear.current(&registry), Err(Error::Missing));
    assert_eq!(hit.current(&registry), Err(Error::Missing));
    assert_eq!(
        sweep(&clear.rotor, &registry, &target, [0., 1.], 3),
        Err(Error::Missing)
    );
    let last = clear.rotor.rebind(&registry, ROTOR, 2, 3)?;
    assert_eq!(last, restored);
    let rerun = Saved::run(last, &registry, &target)?;
    assert_eq!(rerun.current(&registry)?, hit.report);
    Ok(())
}
