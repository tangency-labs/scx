// Written for solidcorex.
use super::*;
use scx_field::GraphBuilder;

#[test]
fn composed_sections() -> Result<(), Error> {
    let mut g = GraphBuilder::new();
    let xyz = g.coordinates()?;
    let torus = g.torus(xyz, 3., 1.)?;
    let shell = g.shell(torus, 0.25)?;
    let [x, y, z] = g.twist_z(xyz, std::f64::consts::FRAC_PI_2)?;
    let half = g.constant(0.5)?;
    let xx = g.abs(x)?;
    let yy = g.abs(y)?;
    let a = g.sub(xx, half)?;
    let two = g.constant(2.)?;
    let b = g.sub(yy, two)?;
    let rectangle = g.intersection(a, b)?;
    let bar = g.extrude(rectangle, z, 2.)?;
    let blend = g.smooth_union(torus, bar, 0.4)?;
    let mut graph = g.finish(shell)?;
    let e = Evaluator::new(&graph, None)?;
    assert_eq!(e.sample([3., 0., 0.])?, 0.75);
    assert_eq!(e.sample([4., 0., 0.])?, -0.25);
    graph.root = bar;
    let bar_eval = Evaluator::new(&graph, None)?;
    assert!(bar_eval.sample([1., 0., 0.])? > 0.);
    assert!(bar_eval.sample([1., 0., 1.])? < 0.);
    assert!(bar_eval.sample([0., 0., 3.])? > 0.);
    graph.root = blend;
    let blended = Evaluator::new(&graph, None)?;
    assert!((blended.sample([0., 2., 0.])? + 0.1).abs() < 1e-14);
    Ok(())
}

#[test]
fn periodic_sheet_conformance() -> Result<(), Error> {
    let mut b = GraphBuilder::new();
    let xyz = b.coordinates()?;
    let field = b.gyroid(xyz, std::f64::consts::TAU)?;
    let root = b.shell(field, 0.2)?;
    let g = Graph::from_bytes(&b.finish(root)?.to_bytes()?)?;
    let e = Evaluator::new(&g, None)?;
    let mut points = Vec::new();
    for i in 1..=2049 {
        let [x, y, z] = [i % 31, i % 29, i % 23].map(|a| f64::from(a) / 4. - 3.);
        let p = [x, y, z];
        points.push(p);
        let [(sx, cx), (sy, cy), (sz, cz)] = p.map(scx_num::fmath::sin_cos);
        let oracle = sx * cy + sy * cz + sz * cx;
        let value = e.sample(p)?;
        assert!((value - (oracle.abs() - 0.2)).abs() < 1e-14);
        let range = e.bounds(Aabb {
            min: p.map(|v| v - 0.01),
            max: p.map(|v| v + 0.01),
        })?;
        assert!(range.lo <= value && value <= range.hi);
        if oracle.abs() > 1e-5 {
            for (axis, derivative) in e.gradient(p)?.into_iter().enumerate() {
                let mut hi = p;
                let mut lo = p;
                *hi.get_mut(axis).ok_or(Error::Invalid)? += 1e-6;
                *lo.get_mut(axis).ok_or(Error::Invalid)? -= 1e-6;
                assert!(((e.sample(hi)? - e.sample(lo)?) / 2e-6 - derivative).abs() < 1e-8);
            }
        }
    }
    for (p, v) in points.iter().copied().zip(e.batch(&points)?) {
        assert_eq!(v.to_bits(), e.sample(p)?.to_bits());
    }
    Ok(())
}
