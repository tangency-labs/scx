// Written for solidcorex. Apache-2.0.
//! Export a field-defined saddle closed to a plane or second saddle, checked before and after STEP.
use scx_brep::{Document, op::PlainCx};
use scx_field::{
    Aabb, Graph,
    Node::{Constant, Mul, Sub, X, Y, Z},
};
use scx_field_eval::Evaluator;
use scx_field_mesh::sheet::{height_sheet_along, height_sheet_pair};
use scx_hybrid::quilt::quilt;
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Axis,
};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::io::Write;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Base {
    Plane,
    Offset,
    Taper,
}

#[derive(Clone, Copy, Debug)]
struct Part {
    axis: Axis,
    reflected: bool,
    base: Base,
}

fn verify(
    body: &scx_brep::Brep,
    [target, tolerance]: [f64; 2],
    cx: &mut scx_brep::op::Cx<'_>,
) -> Result<(), String> {
    let counts = (
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
        body.shells().len(),
        body.regions().len(),
    );
    if counts != (6, 12, 8, 2, 2) {
        return Err(format!("Unexpected topology {counts:?}"));
    }
    let checked = scx_check::contract(body, cx, scx_check::Contacts::Manifold)
        .map_err(|e| format!("contract {e:?}"))?;
    let volume = checked.volume();
    println!("volume {volume:?}");
    if !volume.is_finite()
        || volume.lo <= 0.
        || volume.lo > target + tolerance
        || volume.hi < target - tolerance
    {
        return Err(format!("Unexpected volume {volume:?}"));
    }
    Ok(())
}

// Exercise the return path through a revisioned native field node. On the
// analytic saddle the closest interior point to (1.5,1.5,z) here is (t,t,t²)
// where t³ + (1-z)t = 1.5. The remaining branch has vertical gap 1.
// Each wall is at least 0.5 away for these two probes.
fn check_field(
    body: scx_brep::Brep,
    part: Part,
    work: &mut Budget,
    stop: &Stop,
) -> Result<(), scx_field::Error> {
    use scx_field::Field;
    let native = scx_hybrid::native::BrepSolid::metered_only(body)?;
    let model = |[x, y, z]: [f64; 3]| {
        part.axis
            .cyclic_from_last([x, y, if part.reflected { 5. - z } else { z }])
    };
    let wall = [0.75, 1.5, 1.25];
    if part.base != Base::Plane {
        // Check the witness independently of the signed query. In local
        // coordinates the entire solid has x >= 1 and the wall spans z=1.25.
        let witness = native.closest_with(model(wall).into(), work, stop)?;
        let expected = model([1., 1.5, 1.25]);
        if (witness.distance.mm() - 0.25).abs() > 1e-8
            || witness
                .point
                .to_array()
                .into_iter()
                .zip(expected)
                .any(|(a, b)| (a - b).abs() > 1e-8)
        {
            return Err(scx_field::Error::Defect);
        }
    }
    let mut registry = scx_hybrid::Registry::new();
    let source = registry.insert_brep(1, 1, native)?;
    let plan = source.bind(&registry)?;
    let floor = match part.base {
        // For z = xy/2 the stationary point satisfies
        // t - 1.5 + t(t²/2 - z)/2 = 0 with x = y = t.
        Base::Taper => [
            ([1.5, 1.5, 1.325], -0.135_495_654_354, 0.000_3),
            ([1.5, 1.5, 0.925], 0.138_911_488_386, 0.000_3),
            (wall, 0.25, 1e-8),
        ],
        // Translate the top probes down 0.75 mm and reverse sign.
        Base::Offset => [
            ([1.5, 1.5, 1.70], -0.084_040_428_022, 0.000_3),
            ([1.5, 1.5, 1.30], 0.086_578_862_961, 0.000_3),
            (wall, 0.25, 1e-8),
        ],
        Base::Plane => [
            ([1.5, 1.5, -0.25], 0.25, 1e-8),
            ([1.5, 1.5, 0.25], -0.25, 1e-8),
            ([0.75, 1.5, 0.5], 0.25, 1e-8),
        ],
    };
    for (p, expected, tolerance) in floor.into_iter().chain([
        ([1.5, 1.5, 2.45], 0.084_040_428_022, 0.000_266),
        ([1.5, 1.5, 2.05], -0.086_578_862_961, 0.000_266),
    ]) {
        let is_wall = part.base != Base::Plane && p == wall;
        let p = model(p);
        let d = match plan.sample_with(p, work, stop) {
            // A competing NURBS foot at the layer wall can leave the global
            // minimum undecided. Never promote its upper estimate to a sign.
            Err(scx_field::Error::Unknown) if is_wall => {
                println!("Reopened layer wall at {p:?} undecided");
                continue;
            }
            result => result?,
        };
        if !d.is_finite() || (d - expected).abs() > tolerance {
            return Err(scx_field::Error::Defect);
        }
        println!("Reopened field at {p:?} = {d} mm");
    }
    Ok(())
}

fn solid(design: Part) -> Result<String, String> {
    let Part {
        axis,
        reflected,
        base,
    } = design;
    let target = match base {
        Base::Plane => [2.25, 0.000266],
        Base::Offset => [0.75, 0.000566],
        Base::Taper => [1.125, 0.000566],
    };
    let mut work = Budget::new(10_000_000);
    let stop = Stop::new();
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let [x, y, z] = axis.cyclic_to_last([X, Y, Z]);
    // Reflect the entire solid about local height 2.5, including the floor.
    let (graph, plane, coefficients) = if reflected {
        (
            Graph {
                nodes: vec![x, y, z, Mul(0, 1), Constant(5.), Sub(4, 2), Sub(5, 3)],
                root: 6,
            },
            5.,
            [5., 0., 0., -1.],
        )
    } else {
        (
            Graph {
                nodes: vec![x, y, z, Mul(0, 1), Sub(2, 3)],
                root: 4,
            },
            0.,
            [0., 0., 0., 1.],
        )
    };
    let field = Evaluator::new(&graph, None).map_err(|e| format!("{e:?}"))?;
    let domain = Aabb {
        min: axis.cyclic_from_last([1., 1., 0.]),
        max: axis.cyclic_from_last([2., 2., 5.]),
    };
    let (sheet, second) = if base == Base::Plane {
        let sheet = height_sheet_along(&field, domain, axis, 0.16, 16384, &mut work, &stop)
            .map_err(|e| format!("{e:?}"))?;
        (sheet, None)
    } else {
        // For F = height - xy, subtract F from -0.75 or -xy/2.
        // The second graph uses the same xy product at node 3.
        let mut lower = graph;
        let mut rhs = lower.nodes.len() as u32;
        let mut reference = coefficients;
        if base == Base::Taper {
            lower.nodes.extend([Constant(-0.5), Mul(rhs, 3)]);
            rhs += 1;
            reference[3] *= 0.5;
        } else {
            lower.nodes.push(Constant(-0.75));
            reference[0] += if reflected { 0.75 } else { -0.75 };
        }
        lower.nodes.push(Sub(rhs, lower.root));
        lower.root = rhs + 1;
        let other = Evaluator::new(&lower, None).map_err(|e| format!("{e:?}"))?;
        let [sheet, floor] = height_sheet_pair(
            [&field, &other],
            domain,
            axis,
            // Tighter root brackets keep the second cap under its 0.0003 mm bound.
            if base == Base::Taper { 0.125 } else { 0.16 },
            32768,
            &mut work,
            &stop,
        )
        .map_err(|e| format!("{e:?}"))?;
        println!(
            "Shared grid {:?}, {} visits, {} work",
            sheet.shape(),
            sheet.mesh().visited_cells + floor.mesh().visited_cells,
            work.used()
        );
        (sheet, Some((floor, reference)))
    };
    let result = quilt(&sheet, 0.8, &mut work, &stop).map_err(|e| format!("{e:?}"))?;
    let bound = result
        .bilinear_error(coefficients, &mut work, &stop)
        .map_err(|e| format!("{e:?}"))?;
    if bound >= 0.000266 {
        return Err(format!("Saddle error bound too large {bound}"));
    }
    let panels = if let Some((other, reference)) = second {
        let bottom = quilt(&other, 0.8, &mut work, &stop).map_err(|e| format!("{e:?}"))?;
        let error = bottom
            .bilinear_error(reference, &mut work, &stop)
            .map_err(|e| format!("{e:?}"))?;
        if error >= 0.0003 {
            return Err(format!("Lower saddle error bound too large {error}"));
        }
        let gap = result
            .height_gap(&bottom, &mut work, &stop)
            .map_err(|e| format!("{e:?}"))?;
        println!("Axial gap {gap:?} mm, second graph bound {error} mm");
        result.panels_between(&bottom, &mut work, &stop)
    } else {
        result.panels_to(plane, &mut work, &stop)
    }
    .map_err(|e| format!("{e:?}"))?;
    let mut sheets = Vec::new();
    for s in panels {
        let made = scx_make::nurbs_sheet(s, None, &mut cx).map_err(|e| format!("sheet {e:?}"))?;
        sheets.push(made.body);
    }
    let refs = sheets.iter().collect::<Vec<_>>();
    let joined = scx_stitch::stitch(&refs, scx_stitch::Want::Solid, &mut cx)
        .map_err(|e| format!("stitch {e:?}"))?;
    if joined.report.joined.len() != 12
        || !joined.report.left.is_empty()
        || !joined.report.split.is_empty()
        || !joined.report.removed.is_empty()
    {
        return Err("Incomplete stitch".into());
    }
    let made = joined.done;
    verify(&made.body, target, &mut cx)?;
    let name = match base {
        Base::Taper => "Implicit tapered saddle",
        Base::Offset => "Implicit saddle layer",
        Base::Plane => "Implicit saddle solid",
    };
    let file = write_bodies(
        name,
        &[Body::new(name, &made.body)],
        &WriteOptions::default(),
        &mut cx,
    )
    .map_err(|e| format!("{e:?}"))?;
    let text = file.into_parts().0.text;
    let exchange = scx_p21::parse(&text)
        .map_err(|e| format!("{e:?}"))?
        .exchange;
    let imported = scx_step::import(&exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|e| format!("{e:?}"))?;
    let [part] = imported.built.as_slice() else {
        return Err("Expected a single solid".into());
    };
    if !imported.unbuilt.is_empty() || !part.findings.is_clean() {
        return Err(format!(
            "Unexpected STEP topology or findings {:?}",
            part.findings
        ));
    }
    verify(&part.body, target, &mut cx)?;
    check_field(part.body.clone(), design, &mut work, &stop).map_err(|e| format!("field {e:?}"))?;
    println!(
        "{} first graph triangles, six NURBS faces, twelve edges, first graph bound {bound} mm, {} bytes",
        sheet.mesh().triangles.len(),
        text.len()
    );
    Ok(text)
}

#[test]
fn saddle_solid_round_trip() -> Result<(), String> {
    for axis in Axis::ALL {
        for reflected in [false, true] {
            for base in [Base::Plane, Base::Offset, Base::Taper] {
                let part = Part {
                    axis,
                    reflected,
                    base,
                };
                solid(part).map_err(|e| format!("{part:?} {e}"))?;
            }
        }
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let mut args = std::env::args_os().skip(1);
    let path = args.next();
    let direction = args.next().unwrap_or_else(|| "z".into());
    let (axis, reflected) = match direction.to_str() {
        Some("x") => (Axis::X, false),
        Some("y") => (Axis::Y, false),
        Some("z") => (Axis::Z, false),
        Some("-x") => (Axis::X, true),
        Some("-y") => (Axis::Y, true),
        Some("-z") => (Axis::Z, true),
        _ => return Err("Expected x, y, z, -x, -y or -z".into()),
    };
    let base = match (args.next(), args.next()) {
        (None, None) => Base::Plane,
        (Some(flag), None) if flag == "--layer" => Base::Offset,
        (Some(flag), None) if flag == "--taper" => Base::Taper,
        _ => return Err("Usage: quilt_solid [path [direction [--layer | --taper]]]".into()),
    };
    let text = solid(Part {
        axis,
        reflected,
        base,
    })?;
    if let Some(path) = path {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    }
    Ok(())
}
