// Written for solidcorex. Apache-2.0.
//! Millimetres in the motor part frame. The saddle cups the lower semicircle.
use scx_field::{Error, Field, Graph, GraphBuilder, Node, Vec3};
use scx_field_eval::Evaluator;
use scx_hybrid::{Cylinder, NativeSolid, Registry};
use scx_num::budget::{Budget, Stop};

pub const Y: f64 = -2.7;
// Within this single-asset fixture every clearance defines a separate keep-out.
// Positive case radii sort numerically by their IEEE bit pattern.
fn motor_key(gap: f64) -> u64 {
    gap.to_bits()
}
const REVISION: u64 = 1;

pub fn mount(radius: f64, gap: f64) -> Result<Graph, Error> {
    drilled_stock(Some(Node::External {
        id: motor_key(gap),
        revision: radius.to_bits(),
    }))
}

// The preview cuts the analytic envelope before drilling, preserving the v1
// graph bytes. Native subtraction starts from the already drilled stock.
pub fn drilled_stock(proxy: Option<Node>) -> Result<Graph, Error> {
    let mut g = GraphBuilder::new();
    let mut stock = g.push(Node::Box {
        center: [0., Y, -3.25],
        half: [9., 3., 3.25],
    })?;
    if let Some(proxy) = proxy {
        let child = g.push(proxy)?;
        let case = g.push(Node::Rigid {
            child,
            rotation: [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
            translation: [0., Y, 0.],
        })?;
        stock = g.push(Node::Difference(stock, case))?;
    }
    let left = g.push(Node::External {
        id: 100,
        revision: REVISION,
    })?;
    let right = g.push(Node::External {
        id: 101,
        revision: REVISION,
    })?;
    let bores = g.push(Node::Union(left, right))?;
    let root = g.push(Node::Difference(stock, bores))?;
    g.finish(root)
}

pub fn bind(radius: f64, gap: f64) -> Result<Registry, Error> {
    let mut refs = holes()?;
    // Local Z maps to motor Y. Use the cylindrical case in the saddle span.
    refs.insert(
        motor_key(gap),
        radius.to_bits(),
        Cylinder::new([0.; 3], radius, 10.)?,
        gap,
    )?;
    Ok(refs)
}

pub fn holes() -> Result<Registry, Error> {
    let mut refs = Registry::new();
    for (id, x) in [(100, -7.), (101, 7.)] {
        refs.insert(id, REVISION, Cylinder::new([x, Y, -3.25], 0.85, 5.)?, 0.)?;
    }
    Ok(refs)
}

pub fn check_samples(
    motor: &dyn NativeSolid,
    field: &dyn Field,
    radius: f64,
    gap: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<usize, Error> {
    let mut checked = 0;
    for y in [Y - 2., Y, Y + 2.] {
        for i in 1..16 {
            let (s, c) = scx_num::fmath::sin_cos(f64::from(i) * std::f64::consts::PI / 16.);
            let point = |r: f64| -> Vec3 { [r * c, y, -r * s] };
            let p = point(radius + gap);
            let d = motor.signed_distance_with(p, budget, stop)?;
            if (d - gap).abs() > 1e-7
                || field.sample_with(p, budget, stop)?.abs() > 1e-7
                || field.sample_with(point(radius + gap - 0.01), budget, stop)? <= 0.
                || field.sample_with(point(radius + gap + 0.01), budget, stop)? >= 0.
            {
                return Err(Error::Invalid);
            }
            checked += 1;
        }
    }
    for x in [-7., 7.] {
        if field.sample_with([x, Y, -3.], budget, stop)? <= 0.
            || field.sample_with([x + 1., Y, -3.], budget, stop)? >= 0.
        {
            return Err(Error::Invalid);
        }
    }
    Ok(checked)
}

pub fn check_revision(
    graph: &Graph,
    mut refs: Registry,
    radius: f64,
    gap: f64,
) -> Result<(), Error> {
    refs.insert(
        motor_key(gap),
        (radius + 0.1).to_bits(),
        Cylinder::new([0.; 3], radius + 0.1, 10.)?,
        gap,
    )?;
    let old = Evaluator::new(graph, Some(&refs)).and_then(|query| query.sample([0., Y, -4.5]));
    if old != Err(Error::Missing) {
        return Err(Error::Invalid);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reopen_resize_and_reject_stale_binding() -> Result<(), Error> {
        let graph = Graph::from_bytes(&mount(4.25, 0.25)?.to_bytes()?)?;
        let refs = bind(4.25, 0.25)?;
        let first = Evaluator::new(&graph, Some(&refs))?;
        let p = [0., Y, -4.6];
        assert!(first.sample(p)? < 0.);
        for other in [bind(4.35, 0.25)?, bind(4.25, 0.25_f64.next_up())?] {
            let old = Evaluator::new(&graph, Some(&other)).and_then(|query| query.sample(p));
            assert_eq!(old, Err(Error::Missing));
        }
        let wider = bind(4.25, 0.5)?;
        assert!(Evaluator::new(&mount(4.25, 0.5)?, Some(&wider))?.sample(p)? > 0.);
        check_revision(&graph, refs, 4.25, 0.25)
    }
}
