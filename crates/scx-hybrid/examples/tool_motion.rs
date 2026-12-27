// Written for solidcorex. Apache-2.0.
//! Move a three-ball cover through the flange in `field_flange`.
//! Optionally pass the STEP file written by that example.
use scx_brep::{Document, op::PlainCx};
use scx_field::{Error, GraphBuilder};
use scx_field_eval::Evaluator;
use scx_hybrid::{
    native::BrepSolid,
    sweep::motion::{BallPath, Motion, Pose, Rates, ToolBall},
};
use scx_num::{
    budget::{Budget, Stop},
    extent1d::Extent1d,
    frame::Frame,
    interval::Ivl,
    units::Length,
    vector3d::{Point3, Vec3},
};

const MM: fn(f64) -> Length = Length::from_mm;

// Curved tool-origin path with independent yaw and tilt. The entire
// example uses one dimensionless parameter t in [0, 1].
struct Pass {
    shift: f64,
}

impl Motion for Pass {
    fn pose(&self, t: f64, _: &mut Budget, _: &Stop) -> Result<Pose, Error> {
        let zero = Ivl::from(0.);
        let one = Ivl::from(1.);
        let half = Ivl::from(0.5);
        let two = Ivl::from(2.);
        let t = Ivl::from(t);
        let u = two.mul_ulp(t).sub_ulp(one);
        let origin = [
            Ivl::from(self.shift).add_ulp(half.mul_ulp(u)),
            half.mul_ulp(u.square().sub_ulp(one)),
            Ivl::from(16.).mul_ulp(u),
        ];
        // cos and sin of 2 atan(s), with interval arithmetic throughout.
        let turn = |s: Ivl| {
            let den = one.add_ulp(s.square());
            (
                one.sub_ulp(s.square()).div_ulp(den),
                two.mul_ulp(s).div_ulp(den),
            )
        };
        let (cy, sy) = turn(t.mul_ulp(half));
        let (ct, st) = turn(u.mul_ulp(Ivl::from(0.125)));
        // Columns of Rz(yaw) Ry(tilt).
        let x = [cy.mul_ulp(ct), sy.mul_ulp(ct), zero.sub_ulp(st)];
        let y = [zero.sub_ulp(sy), cy, zero];
        let z = [cy.mul_ulp(st), sy.mul_ulp(st), ct];
        let mid = |v: Ivl| v.lo.midpoint(v.hi);
        let frame = Frame::new(
            Point3::from(origin.map(mid)),
            Vec3::from(z.map(mid)),
            Vec3::from(x.map(mid)),
        )
        .ok_or(Error::Invalid)?;
        Pose::enclosing(frame, origin, [x, y, z])
    }

    fn rates(&self, _: Extent1d, _: &mut Budget, _: &Stop) -> Result<Rates, Error> {
        // Origin velocity (1, 2u, 32) has norm <= sqrt(1029) < 33.
        // d/dt of 2 atan(s) has magnitude <= 2 |s'|. The yaw and
        // tilt rates are at most 1 and 1/2, so their sum suffices.
        Ok(Rates {
            translation: 33.,
            rotation: 1.5,
        })
    }
}

fn cover() -> Result<[ToolBall; 3], Error> {
    // Every point in a cylinder 4 mm long, radius 0.75 mm, lies
    // within sqrt(1^2 + 0.75^2) mm of at least one centre.
    let ball = |z| ToolBall::new(Vec3::new(0., 0., z), MM(1.25));
    Ok([ball(0.)?, ball(2.)?, ball(4.)?])
}

// Same dimensions as the STEP example. Express the through holes
// directly in the field so every leaf supplies interval bounds.
fn flange() -> Result<Evaluator<'static>, Error> {
    let mut b = GraphBuilder::new();
    let [x, y, z] = b.coordinates()?;
    let radial = b.radial(x, y)?;
    let mut cylinder = |r, half| {
        let radius = b.constant(r)?;
        let disk = b.sub(radial, radius)?;
        b.extrude(disk, z, half)
    };
    let base = cylinder(28., 4.)?;
    let hub = cylinder(15., 9.)?;
    let bore = cylinder(8., 12.)?;
    let stock = b.union(base, hub)?;
    let mut root = b.difference(stock, bore)?;
    let r = b.constant(2.5)?;
    for (dx, dy) in [(15., 15.), (-15., 15.), (-15., -15.), (15., -15.)] {
        let dx = b.constant(dx)?;
        let dy = b.constant(dy)?;
        let x = b.sub(x, dx)?;
        let y = b.sub(y, dy)?;
        let dist = b.radial(x, y)?;
        let disk = b.sub(dist, r)?;
        let cutter = b.extrude(disk, z, 6.)?;
        root = b.difference(root, cutter)?;
    }
    Evaluator::new(&b.finish(root)?, None)
}

fn explain(e: impl std::fmt::Debug) -> String {
    format!("{e:?}")
}

fn read(path: std::ffi::OsString) -> Result<BrepSolid, String> {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let text = std::fs::read_to_string(path).map_err(explain)?;
    let parsed = scx_p21::parse(&text).map_err(explain)?;
    if !parsed.warnings.is_empty() {
        return Err("Expected no STEP parse warnings".into());
    }
    let imported = scx_step::import(&parsed.exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(explain)?;
    let [part] = imported.built.as_slice() else {
        return Err("Expected one closed STEP body".into());
    };
    if !imported.unbuilt.is_empty()
        || !part.findings.is_clean()
        || part.kind != scx_step::SolidOrSheet::Solid
    {
        return Err("Expected a clean STEP import".into());
    }
    let checked = scx_check::contract_with_budget(
        &part.body,
        &mut cx,
        scx_check::Contacts::Manifold,
        &mut Budget::new(10_000_000),
    )
    .map_err(explain)?;
    BrepSolid::metered_only(checked.into_body()).map_err(explain)
}

fn main() -> Result<(), String> {
    let field = flange().map_err(explain)?;
    let step = std::env::args_os().nth(1).map(read).transpose()?;
    let stop = Stop::new();
    let domain = Extent1d::new(0., 1.).ok_or("bad domain")?;
    let tool = cover().map_err(explain)?;
    for shift in [0., 10.] {
        let pass = Pass { shift };
        let path = BallPath::new(&tool, &pass, domain, 63).map_err(explain)?;
        let mut work = Budget::new(10_000_000);
        let report = path
            .against_field(&field, MM(0.05), 1024, &mut work, &stop)
            .map_err(explain)?;
        println!(
            "Field, shift {shift} mm, {} work units, {report:?}",
            work.used()
        );
        if let Some(body) = &step {
            let mut work = Budget::new(10_000_000);
            let report = path.against_brep(body, &mut work, &stop).map_err(explain)?;
            println!(
                "STEP, shift {shift} mm, {} work units, {report:?}",
                work.used()
            );
        }
    }
    Ok(())
}

#[test]
fn shift_from_bore_to_material() -> Result<(), Error> {
    use scx_hybrid::sweep::motion::Outcome;
    let target = flange()?;
    let tool = cover()?;
    let domain = Extent1d::new(0., 1.).ok_or(Error::Invalid)?;
    let run = |shift| {
        BallPath::new(&tool, &Pass { shift }, domain, 63)?.against_field(
            &target,
            MM(0.05),
            1024,
            &mut Budget::new(10_000_000),
            &Stop::new(),
        )
    };
    assert_eq!(run(0.)?.outcome, Outcome::Separated);
    assert!(matches!(
        run(10.)?.outcome,
        Outcome::Overlap {
            at: 0.5,
            ball: 0,
            ..
        }
    ));
    Ok(())
}
