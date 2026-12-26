// Written for solidcorex. Apache-2.0.
//! Export a field-defined saddle closed to a plane or second saddle, checked before and after STEP.
use scx_brep::{Document, op::PlainCx};
use scx_field::{
    Aabb, Graph,
    Node::{Constant, Mul, Sub, X, Y, Z},
};
use scx_field_eval::Evaluator;
use scx_field_mesh::sheet::{height_sheet_along, height_sheet_pair};
use scx_hybrid::quilt::{graph_between_caps, quilt};
use scx_num::{
    budget::{Budget, Stop},
    vector3d::Axis,
};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::io::Write;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Base {
    Plane,
    Offset(f64),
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

// On the diagonal the derivative of t³+(1-z)t is positive on [1,2]
// for these probes. The other stationary branch and all rims are farther.
fn saddle_distance(z: f64) -> f64 {
    let (mut a, mut b) = (1_f64, 2_f64);
    for _ in 0..54 {
        let t = a.midpoint(b);
        if t * (t * t + 1. - z) < 1.5 {
            a = t;
        } else {
            b = t;
        }
    }
    let t = a.midpoint(b);
    let dx = t - 1.5;
    let dz = t * t - z;
    (2. * dx * dx + dz * dz).sqrt().copysign(z - 2.25)
}

// Exercise the return path through a revisioned native field node. On the
// analytic saddle the closest interior point to (1.5,1.5,z) here is (t,t,t²)
// where t³ + (1-z)t = 1.5. The remaining branch has vertical gap 1.
// Each wall is at least 0.5 away for these two probes.
fn check_field(
    body: scx_brep::Brep,
    part: Part,
    portable: &Graph,
    work: &mut Budget,
    stop: &Stop,
) -> Result<(), scx_field::Error> {
    use scx_field::Field;
    let standalone = Evaluator::new(portable, None)?;
    let native = scx_hybrid::native::BrepSolid::metered_only(body)?;
    let model = |[x, y, z]: [f64; 3]| {
        part.axis
            .cyclic_from_last([x, y, if part.reflected { 5. - z } else { z }])
    };
    // Keep probes close to their own cap as the axial gap shrinks.
    let (shift, offset) = match part.base {
        Base::Offset(gap) => ((0.25_f64).min(gap / 2.), (0.2_f64).min(gap / 3.)),
        _ => (0.25, 0.2),
    };
    let wall = [0.75, 1.5, 1.5 - shift];
    let above = 2.25 + offset;
    let below = 2.25 - offset;
    let da = saddle_distance(above);
    let db = saddle_distance(below);
    if part.base != Base::Plane {
        // Check the witness independently of the signed query. In local
        // coordinates the entire solid has x >= 1 and the wall spans the chosen height.
        let witness = native.closest_with(model(wall).into(), work, stop)?;
        let expected = model([1., 1.5, wall[2]]);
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
        // Translate the top probes by the axial gap and reverse sign.
        Base::Offset(gap) => [
            ([1.5, 1.5, above - gap], -da, 0.000_3),
            ([1.5, 1.5, below - gap], -db, 0.000_3),
            (wall, 0.25, 1e-8),
        ],
        Base::Plane => [
            ([1.5, 1.5, -0.25], 0.25, 1e-8),
            ([1.5, 1.5, 0.25], -0.25, 1e-8),
            ([0.75, 1.5, 0.5], 0.25, 1e-8),
        ],
    };
    for (p, expected, tolerance) in floor.into_iter().chain([
        ([1.5, 1.5, above], da, 0.000_266),
        ([1.5, 1.5, below], db, 0.000_266),
    ]) {
        let is_wall = part.base != Base::Plane && p == wall;
        let p = model(p);
        let value = standalone.sample_with(p, work, stop)?;
        if !value.is_finite() || value * expected <= 0. {
            return Err(scx_field::Error::Defect);
        }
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

fn solid(design: Part) -> Result<(String, Vec<u8>), String> {
    let Part {
        axis,
        reflected,
        base,
    } = design;
    let target = match base {
        Base::Plane => [2.25, 0.000266],
        Base::Offset(gap) => [gap, 0.000566],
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
        // For F = height - xy, subtract F from -gap or -xy/2.
        // The second graph uses the same xy product at node 3.
        let mut lower = graph;
        let mut rhs = lower.nodes.len() as u32;
        let mut reference = coefficients;
        if let Base::Offset(gap) = base {
            lower.nodes.push(Constant(-gap));
            reference[0] += if reflected { gap } else { -gap };
        } else {
            lower.nodes.extend([Constant(-0.5), Mul(rhs, 3)]);
            rhs += 1;
            reference[3] *= 0.5;
        }
        lower.nodes.push(Sub(rhs, lower.root));
        lower.root = rhs + 1;
        let other = Evaluator::new(&lower, None).map_err(|e| format!("{e:?}"))?;
        let [sheet, floor] = height_sheet_pair(
            [&field, &other],
            domain,
            axis,
            // Tighter root brackets keep the second cap under its 0.0003 mm bound.
            if base == Base::Offset(0.75) {
                0.16
            } else {
                0.125
            },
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
        // For a reflected offset the stored reference constant 5 + gap
        // can differ from the exact sum by at most half an ulp on [5,6].
        let error = if reflected && matches!(base, Base::Offset(_)) {
            (error + 4. * f64::EPSILON).next_up()
        } else {
            error
        };
        if error >= 0.0003 {
            return Err(format!("Lower saddle error bound too large {error}"));
        }
        let gap = result
            .height_gap(&bottom, &mut work, &stop)
            .map_err(|e| format!("{e:?}"))?;
        println!("Axial gap {gap:?} mm, second graph bound {error} mm");
        if gap.lo <= 0. {
            return Err(format!(
                "Cannot prove positive separation on this grid, axial gap {gap:?} mm"
            ));
        }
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
        Base::Offset(_) => "Implicit saddle layer",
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
    // Only this fixture has two known full caps and the four prescribed
    // walls. Extracting underlying surfaces in general would discard trims.
    let caps = part
        .body
        .faces()
        .filter_map(|face| {
            use scx_nurbs_surface::ParamAxis::{U, V};
            match face.surface() {
                scx_surface::Surface::Nurbs(n) if n.degree(U) == 2 && n.degree(V) == 2 => {
                    Some(n.as_ref())
                }
                _ => None,
            }
        })
        .collect::<Vec<_>>();
    // STEP import can promote the planar cap. Verify its support before
    // representing it on the same knots as the other cap.
    let flat;
    let [a, b] = match *caps.as_slice() {
        [a, b] => [a, b],
        [a] if base == Base::Plane => {
            let found = part.body.faces().any(|face| {
                let scx_surface::Surface::Plane(p) = face.surface() else {
                    return false;
                };
                let [x, y, z] = axis.cyclic_to_last(p.frame().z().to_point().to_array());
                x == 0.
                    && y == 0.
                    && z.abs() == 1.
                    && axis.cyclic_to_last(p.frame().origin().to_array())[2] == plane
            });
            if !found {
                return Err("Missing expected planar cap".into());
            }
            flat = a
                .with_points(a.points().map(|&p| {
                    let [x, y, _] = axis.cyclic_to_last(p);
                    axis.cyclic_from_last([x, y, plane])
                }))
                .map_err(|e| format!("{e:?}"))?;
            [a, &flat]
        }
        _ => {
            return Err(format!(
                "Expected two cap supports, found {} biquadratics",
                caps.len()
            ));
        }
    };
    let before = work.used();
    let recovered = graph_between_caps([a, b], axis, &mut work, &stop)
        .map_err(|e| format!("cap graph {e:?}"))?;
    // These examples use exact affine grids. The SCFG file alone would
    // lose a nonzero error bound against the exchanged supports.
    if recovered.height_error != 0. {
        return Err(format!("cap grid error {} mm", recovered.height_error));
    }
    let portable = recovered.graph;
    let bytes = portable.to_bytes().map_err(|e| format!("{e:?}"))?;
    let decoded = Graph::from_bytes(&bytes).map_err(|e| format!("{e:?}"))?;
    if decoded != portable {
        return Err("Graph changed during serialization".into());
    }
    println!(
        "{} scalar nodes, {} SCFG bytes, {} conversion units",
        portable.nodes.len(),
        bytes.len(),
        work.used() - before
    );
    check_field(part.body.clone(), design, &decoded, &mut work, &stop)
        .map_err(|e| format!("field {e:?}"))?;
    println!(
        "{} first graph triangles, six NURBS faces, twelve edges, first graph bound {bound} mm, {} bytes",
        sheet.mesh().triangles.len(),
        text.len()
    );
    Ok((text, bytes))
}

#[test]
fn saddle_solid_round_trip() -> Result<(), String> {
    for axis in Axis::ALL {
        for reflected in [false, true] {
            for base in [
                Base::Plane,
                Base::Offset(0.75),
                Base::Offset(0.25),
                Base::Taper,
            ] {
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
    let mut args = std::env::args_os().skip(1).peekable();
    let graph_path = if args.peek().is_some_and(|a| a == "--scfg") {
        args.next();
        Some(args.next().ok_or("Expected a new SCFG path")?)
    } else {
        None
    };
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
        (Some(flag), None) if flag == "--layer" => Base::Offset(0.75),
        (Some(flag), Some(value)) if flag == "--layer" && args.next().is_none() => {
            // Both caps need strict endpoint signs inside the example's box.
            let gap = value
                .to_str()
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|&v| v > 0. && v < 1.)
                .ok_or("Expected an axial gap strictly between 0 and 1 mm")?;
            Base::Offset(gap)
        }
        (Some(flag), None) if flag == "--taper" => Base::Taper,
        _ => return Err(
            "Usage: quilt_solid [--scfg graph.scfg] [path [direction [--layer [gap] | --taper]]]"
                .into(),
        ),
    };
    let (text, bytes) = solid(Part {
        axis,
        reflected,
        base,
    })?;
    if let Some(path) = path {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    }
    if let Some(path) = graph_path {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(&bytes).map_err(|e| e.to_string())?;
    }
    Ok(())
}
