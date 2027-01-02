// Written for solidcorex. Apache-2.0.
//! CO5 (research 74): the brep-bench case runner. brep-bench (Apache-2.0 OR MIT) describes
//! solids in prose with closed-form volume and area; `corpus/brep-bench.tsv` names every case
//! at one commit with its hash, licence and truths. This runner reads the cases from a cache
//! (a checkout of that commit), checks each file against the manifest, builds the cases that
//! have a recipe here with scx and with the pin, and reports each as built, refused (by the
//! error's stable name) or wrong, against the manifest's truths at 1e-6.
//!
//! ```text
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example bbench -- [--cache DIR] [--out FILE] [--no-pin] [group ...]
//! ```
//!
//! `--cache` defaults to `$SCX_BBENCH_DIR`: a clone of the brep-bench repository at the
//! manifest's commit (`git clone` then `git checkout <commit>`); no path of this machine is in
//! the repository. A group is a category (`boolean`) or one case id. A case with no recipe is
//! counted as such, never as a failure. Recipes are plain [`scx_testkit::recipe`] parts and
//! Boolean steps, read by hand from each case's description.
//!
//! `--variants` (research 74 MR1) also builds every case with recipe and truth under each of
//! [`scx_testkit::relations::wide_maps`]: every operand built, then moved, mirrored or scaled
//! by the map, then combined, and graded against the truths times `s³` and `s²`. A variant
//! that refuses or is wrong where the case builds untransformed is listed as a finding.
//!
//! The map rounds every point it moves by up to `4 ε` of the largest coordinate it writes, so
//! the moved input's own volume differs from `s³ V` by up to that times its area (`MR1q`,
//! research 74 §106). The volume grade adds that bound; the area grade is unchanged. The
//! cases it decides are tiny parts far out, whose rounding is a larger share of their volume
//! than the grade.

// A command-line tool over fixed inputs: printing is its output, and the counts are statistics.
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::missing_docs_in_private_items,
    clippy::unnested_or_patterns,
    clippy::redundant_guards,
    clippy::field_reassign_with_default,
    missing_docs
)]

#[path = "../benches/common/blend_cases.rs"]
mod blend_cases;
#[path = "../benches/common/edit_cases.rs"]
mod edit_cases;
#[path = "../benches/common/offset_cases.rs"]
mod offset_cases;
#[path = "../benches/common/shell_cases.rs"]
mod shell_cases;
#[path = "../benches/common/slice_cases.rs"]
mod slice_cases;
#[path = "../benches/common/swept_cases.rs"]
mod swept_cases;

use scx_brep::op::PlainCx;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::process::ExitCode;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_make::{Span, block, cone, cylinder, extrude, sphere, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2 as XP2;
use scx_num::vector3d::{Point3 as XP3, Vec3 as XV3};
use scx_testkit::analytic::Frame as TFrame;
use scx_testkit::profile::Seg;
use scx_testkit::recipe::{Op, Part, Shape, Step};
use scx_testkit::relations::{self, Map};
use sha2::{Digest, Sha256};
use solidcore::mass::integrator::properties as pin_mass;

const MANIFEST: &str = include_str!("../../../corpus/brep-bench.tsv");
/// The grading tolerance of brep-bench (SPEC): relative, volume and area.
const TOL: f64 = 1e-6;
/// The integrators' accuracy, tighter than the grade so the estimate's own error never decides it.
const ACCURACY: f64 = 1e-9;

// ---------------------------------------------------------------------------------------
// The manifest

#[derive(Debug, Clone)]
struct Row {
    id: String,
    sha256: String,
    settled: bool,
    volume: Option<f64>,
    area: Option<f64>,
}

fn parse_manifest(text: &str) -> Result<Vec<Row>, String> {
    let mut rows = Vec::new();
    let mut header = false;
    for (n, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        if !header {
            header = true;
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let &[
            id,
            _url,
            sha256,
            _size,
            licence,
            settled,
            volume,
            area,
            _origin,
        ] = f.as_slice()
        else {
            return Err(format!("brep-bench.tsv line {}: not 9 fields", n + 1));
        };
        if licence.trim().is_empty() {
            return Err(format!(
                "brep-bench.tsv line {}: {id} has no licence",
                n + 1
            ));
        }
        let num = |s: &str| -> Result<Option<f64>, String> {
            if s.is_empty() {
                Ok(None)
            } else {
                s.parse()
                    .map(Some)
                    .map_err(|_| format!("{id}: bad number {s}"))
            }
        };
        rows.push(Row {
            id: id.to_string(),
            sha256: sha256.to_string(),
            settled: settled == "true",
            volume: num(volume)?,
            area: num(area)?,
        });
    }
    Ok(rows)
}

fn hex(bytes: &[u8]) -> String {
    let mut s = String::new();
    for b in bytes {
        let _ = write!(s, "{b:02x}");
    }
    s
}

// ---------------------------------------------------------------------------------------
// The recipes, read from each case's description

struct Recipe {
    base: Part,
    steps: Vec<Step>,
}

fn world(o: [f64; 3]) -> TFrame {
    TFrame {
        origin: o,
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    }
}

/// A frame with axis `z` and first axis `x` (orthogonal unit vectors): `y = z × x`.
fn placed(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> TFrame {
    TFrame {
        origin: o,
        x,
        y: [
            z[1] * x[2] - z[2] * x[1],
            z[2] * x[0] - z[0] * x[2],
            z[0] * x[1] - z[1] * x[0],
        ],
        z,
    }
}

fn blk(o: [f64; 3], size: [f64; 3]) -> Part {
    Part {
        frame: world(o),
        shape: Shape::Block { size },
    }
}

fn cyl(o: [f64; 3], radius: f64, height: f64) -> Part {
    Part {
        frame: world(o),
        shape: Shape::Cylinder { radius, height },
    }
}

fn ball(o: [f64; 3], radius: f64) -> Part {
    Part {
        frame: world(o),
        shape: Shape::Sphere { radius },
    }
}

fn alone(p: Part) -> Recipe {
    Recipe {
        base: p,
        steps: Vec::new(),
    }
}

fn then(base: Part, steps: Vec<(Op, Part)>) -> Recipe {
    Recipe {
        base,
        steps: steps
            .into_iter()
            .map(|(op, tool)| Step { op, tool })
            .collect(),
    }
}

fn recipe(id: &str) -> Option<Recipe> {
    use Op::{Difference as Cut, Intersection as Common, Union as Join};
    let a = || blk([0.0; 3], [10.0, 10.0, 10.0]);
    let b = || blk([5.0, 5.0, 0.0], [10.0, 10.0, 10.0]);
    Some(match id {
        "primitives/box" => alone(blk([0.0; 3], [10.0, 20.0, 30.0])),
        "primitives/cone-frustum" => alone(Part {
            frame: world([0.0; 3]),
            shape: Shape::Cone {
                radii: [5.0, 2.0],
                height: 6.0,
            },
        }),
        "primitives/cylinder" => alone(cyl([0.0; 3], 5.0, 10.0)),
        "primitives/sphere" => alone(ball([0.0; 3], 5.0)),
        "primitives/torus" => alone(Part {
            frame: world([0.0; 3]),
            shape: Shape::Torus {
                major: 10.0,
                minor: 2.0,
            },
        }),
        "primitives/extruded-l" => {
            let pts = [
                [0.0, 0.0],
                [20.0, 0.0],
                [20.0, 5.0],
                [5.0, 5.0],
                [5.0, 15.0],
                [0.0, 15.0],
            ];
            let outer = (0..pts.len())
                .map(|i| Seg::Line {
                    start: pts[i],
                    end: pts[(i + 1) % pts.len()],
                })
                .collect();
            alone(Part {
                frame: world([0.0; 3]),
                shape: Shape::Extrusion {
                    outer,
                    holes: Vec::new(),
                    height: 8.0,
                },
            })
        }
        "boolean/boxes-common" => then(a(), vec![(Common, b())]),
        "boolean/boxes-cut" => then(a(), vec![(Cut, b())]),
        "boolean/boxes-union" => then(a(), vec![(Join, b())]),
        "boolean/boxes-sharing-a-face" => {
            then(a(), vec![(Join, blk([10.0, 0.0, 0.0], [10.0, 10.0, 10.0]))])
        }
        "boolean/boxes-sharing-part-of-a-face" => {
            then(a(), vec![(Join, blk([5.0, 0.0, 10.0], [10.0, 10.0, 10.0]))])
        }
        "boolean/box-minus-through-cylinder" => {
            then(a(), vec![(Cut, cyl([5.0, 5.0, -1.0], 3.0, 12.0))])
        }
        "boolean/spheres-union" => then(
            ball([0.0; 3], 5.0),
            vec![(Join, ball([6.0, 0.0, 0.0], 5.0))],
        ),
        "boolean/sphere-lens" => then(
            ball([0.0; 3], 5.0),
            vec![(Common, ball([6.0, 0.0, 0.0], 5.0))],
        ),
        "boolean/steinmetz-common" | "boolean/steinmetz-union" => {
            let along_x = Part {
                frame: placed([-15.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                shape: Shape::Cylinder {
                    radius: 5.0,
                    height: 30.0,
                },
            };
            let along_y = Part {
                frame: placed([0.0, -15.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                shape: Shape::Cylinder {
                    radius: 5.0,
                    height: 30.0,
                },
            };
            let op = if id.ends_with("common") { Common } else { Join };
            then(along_x, vec![(op, along_y)])
        }
        "boolean/napkin-ring" => then(
            ball([0.0; 3], 5.0),
            vec![(Cut, cyl([0.0, 0.0, -6.0], 3.0, 12.0))],
        ),
        "boolean/hemisphere" => then(
            ball([0.0; 3], 5.0),
            vec![(Cut, blk([-6.0, -6.0, -6.0], [12.0, 12.0, 6.0]))],
        ),
        "boolean/tube" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.0, 0.0, -1.0], 3.0, 12.0))],
        ),
        "boolean/tube-flush-ends" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.0; 3], 3.0, 10.0))],
        ),
        "boolean/sphere-pocket" => then(
            blk([-10.0, -10.0, -10.0], [20.0, 20.0, 10.0]),
            vec![(Cut, ball([0.0; 3], 5.0))],
        ),
        "boolean/half-torus" => then(
            Part {
                frame: world([0.0; 3]),
                shape: Shape::Torus {
                    major: 10.0,
                    minor: 2.0,
                },
            },
            vec![(Cut, blk([-13.0, -13.0, -3.0], [13.0, 26.0, 6.0]))],
        ),
        "boolean/stepped-shaft" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Join, cyl([0.0, 0.0, 10.0], 3.0, 10.0))],
        ),
        "boolean/half-cylinder-boss-tangent" => {
            then(a(), vec![(Join, cyl([10.0, 5.0, 0.0], 5.0, 10.0))])
        }
        "boolean/offset-hole-sphere" => then(
            ball([0.0; 3], 20.0),
            vec![(
                Cut,
                Part {
                    frame: placed([5.0, -25.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                    shape: Shape::Cylinder {
                        radius: 6.0,
                        height: 50.0,
                    },
                },
            )],
        ),
        "boolean/drilled-plate" => then(
            blk([0.0; 3], [100.0, 20.0, 10.0]),
            (1..=9)
                .map(|i| (Cut, cyl([f64::from(i) * 10.0, 10.0, -1.0], 2.0, 12.0)))
                .collect(),
        ),
        _ => return recipe_tangent(id),
    })
}

/// A cylinder along `dir` (a unit vector) from `from`, with a perpendicular first axis.
fn along(from: [f64; 3], dir: [f64; 3], radius: f64, height: f64) -> Part {
    // The axis with the smallest component of `dir` makes the perpendicular well-conditioned.
    let helper = if dir[0].abs() <= dir[1].abs() && dir[0].abs() <= dir[2].abs() {
        [1.0, 0.0, 0.0]
    } else if dir[1].abs() <= dir[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let d = dir[0] * helper[0] + dir[1] * helper[1] + dir[2] * helper[2];
    let mut x = [
        helper[0] - d * dir[0],
        helper[1] - d * dir[1],
        helper[2] - d * dir[2],
    ];
    let n = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    x = x.map(|c| c / n);
    Part {
        frame: placed(from, dir, x),
        shape: Shape::Cylinder { radius, height },
    }
}

fn cone_at(o: [f64; 3], radii: [f64; 2], height: f64) -> Part {
    Part {
        frame: world(o),
        shape: Shape::Cone { radii, height },
    }
}

fn torus_at(major: f64, minor: f64) -> Part {
    Part {
        frame: world([0.0; 3]),
        shape: Shape::Torus { major, minor },
    }
}

/// The second batch: two-operand Booleans of primitives (the tangent, scale and cone cases).
fn recipe_tangent(id: &str) -> Option<Recipe> {
    use Op::{Difference as Cut, Intersection as Common, Union as Join};
    let ex = [1.0, 0.0, 0.0];
    let ey = [0.0, 1.0, 0.0];
    let op_of = |suffix: &str| match suffix {
        "common" => Some(Common),
        "cut" => Some(Cut),
        "united" | "union" => Some(Join),
        _ => None,
    };
    // Cases named `<stem>-<op>`: a pair of the same shape, the second moved.
    if let Some(stem_op) = id.strip_prefix("tangent/small-") {
        let (stem, suffix) = stem_op.rsplit_once('-')?;
        let op = op_of(suffix)?;
        let (r, h, s) = (0.00075, 0.0015, 0.0015);
        return Some(match stem {
            "cube-raised-a-hundredth" => then(
                blk([0.0; 3], [s; 3]),
                vec![(op, blk([0.0, 0.0, 1.5e-5], [s; 3]))],
            ),
            "cylinder-raised-a-hundredth" => then(
                cyl([0.0; 3], r, h),
                vec![(op, cyl([0.0, 0.0, 1.5e-5], r, h))],
            ),
            "cylinder-slid-a-fiftieth" => then(
                cyl([0.0; 3], r, h),
                vec![(op, cyl([1.5e-5, 0.0, 0.0], r, h))],
            ),
            _ => return None,
        });
    }
    let viviani = |scale: f64, op: Op| {
        then(
            ball([0.0; 3], 10.0 * scale),
            vec![(
                op,
                cyl([5.0 * scale, 0.0, -12.0 * scale], 5.0 * scale, 24.0 * scale),
            )],
        )
    };
    Some(match id {
        "tangent/viviani-common" => viviani(1.0, Common),
        "tangent/viviani-cut" => viviani(1.0, Cut),
        "tangent/viviani-union" => viviani(1.0, Join),
        "scale/viviani-common-a-thousand-times-larger" => viviani(1000.0, Common),
        "scale/viviani-cut-a-thousand-times-larger" => viviani(1000.0, Cut),
        "scale/viviani-union-a-thousand-times-larger" => viviani(1000.0, Join),
        "tangent/ball-in-band" => then(
            ball([0.0; 3], 5.0),
            vec![(Join, cyl([0.0, 0.0, -3.0], 5.0, 6.0))],
        ),
        "tangent/coaxial-overlap" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Join, cyl([0.0, 0.0, 6.0], 5.0, 10.0))],
        ),
        "tangent/cube-turned-a-hair" => {
            let t = 0.001_f64.to_radians();
            let (c, s) = (t.cos(), t.sin());
            then(
                blk([-5.0, -5.0, 0.0], [10.0; 3]),
                vec![(
                    Join,
                    Part {
                        frame: placed(
                            [-5.0 * c + 5.0 * s, -5.0 * s - 5.0 * c, 0.0],
                            [0.0, 0.0, 1.0],
                            [c, s, 0.0],
                        ),
                        shape: Shape::Block { size: [10.0; 3] },
                    },
                )],
            )
        }
        "tangent/cylinder-bored-to-a-ten-thousandth-wall" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.0; 3], 4.9999, 10.0))],
        ),
        "tangent/cylinder-bored-to-a-thirty-thousandth-wall" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.0; 3], 4.99997, 10.0))],
        ),
        "tangent/cylinder-bored-to-a-thousandth-wall" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.0; 3], 4.999, 10.0))],
        ),
        "tangent/cone-hollowed-to-a-thousandth-wall" => then(
            cone_at([0.0; 3], [5.0, 0.0], 10.0),
            vec![(Cut, cone_at([0.0; 3], [4.999, 0.0], 10.0))],
        ),
        "tangent/cylinder-inscribed-through-a-cube" => then(
            blk([-5.0; 3], [10.0; 3]),
            vec![(Join, along([-10.0, 0.0, 0.0], ex, 5.0, 20.0))],
        ),
        "tangent/equal-cylinders-crossing-a-hair-apart" => then(
            along([-7.0, 0.0, 0.0], ex, 3.5, 14.0),
            vec![(Common, along([0.0, -7.0, 0.0002], ey, 3.5, 14.0))],
        ),
        "tangent/grazing-cylinders" => then(
            along([-15.0, 0.0, 0.0], ex, 5.0, 30.0),
            vec![(Common, along([0.0, -15.0, 9.99], ey, 5.0, 30.0))],
        ),
        "tangent/tangent-tee-common" | "tangent/tangent-tee-union" => then(
            along([-15.0, 0.0, 0.0], ex, 5.0, 30.0),
            vec![(
                if id.ends_with("common") { Common } else { Join },
                along([0.0, -15.0, 2.0], ey, 3.0, 30.0),
            )],
        ),
        "tangent/crossed-cylinders-a-hair-deep-united" => then(
            along([-13.0, 0.0, 0.0], ex, 2.0, 26.0),
            vec![(Join, along([0.0, -13.0, 7.499_995], ey, 5.5, 26.0))],
        ),
        "tangent/thin-lens" => then(
            ball([0.0; 3], 5.0),
            vec![(Common, ball([9.999_999, 0.0, 0.0], 5.0))],
        ),
        "tangent/torus-in-drum" => then(
            torus_at(10.0, 3.0),
            vec![(Join, cyl([0.0, 0.0, -1.0], 13.0, 2.0))],
        ),
        "tangent/torus-through-a-square-slab" => then(
            torus_at(10.0, 3.0),
            vec![(Join, blk([-13.0, -13.0, -1.0], [26.0, 26.0, 2.0]))],
        ),
        "tangent/inscribed-ball-common" => then(
            blk([0.0; 3], [10.0; 3]),
            vec![(Common, ball([5.0; 3], 5.0))],
        ),
        "tangent/inscribed-ball-union" => {
            then(blk([0.0; 3], [10.0; 3]), vec![(Join, ball([5.0; 3], 5.0))])
        }
        "tangent/knife-edge-dish" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, ball([0.0, 0.0, 10.0], 5.0))],
        ),
        "tangent/midsphere-common" => then(
            blk([-5.0; 3], [10.0; 3]),
            vec![(Common, ball([0.0; 3], 50.0_f64.sqrt()))],
        ),
        "tangent/ice-cream-cone" => then(
            ball([0.0; 3], 15.0),
            vec![(Join, cone_at([0.0, 0.0, -25.0], [0.0, 12.0], 16.0))],
        ),
        "tangent/cone-tip-on-face" => then(
            blk([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
            vec![(Join, cone_at([0.0; 3], [0.0, 5.0], 15.0))],
        ),
        "tangent/bore-a-micron-from-the-wall" => then(
            cyl([0.0; 3], 5.0, 10.0),
            vec![(Cut, cyl([0.999_999, 0.0, -1.0], 4.0, 12.0))],
        ),
        "tangent/boxes-a-hair-apart-united" => then(
            blk([0.0; 3], [10.0, 6.0, 4.0]),
            vec![(
                Join,
                blk(
                    [-1e-7, 2e-7, -1e-5],
                    [10.0 + 1e-6 + 1e-7, 6.0 - 1e-8 - 2e-7, 4.0 + 5e-8 + 1e-5],
                ),
            )],
        ),
        "tangent/pole-cap-a-ten-thousandth-high" => then(
            ball([0.0; 3], 5.0),
            vec![(Common, blk([-6.0, -6.0, 4.9999], [12.0, 12.0, 2.0]))],
        ),
        "tangent/small-cylinder-widened-a-hundredth-cut" => then(
            cyl([0.0; 3], 0.0007575, 0.0015),
            vec![(Cut, cyl([0.0; 3], 0.00075, 0.0015))],
        ),
        "tangent/small-box-widened-a-hundredth-cut" => then(
            blk([-0.0007575, -0.0007575, 0.0], [0.001515, 0.001515, 0.0015]),
            vec![(
                Cut,
                blk([-0.00075, -0.00075, 0.0], [0.0015, 0.0015, 0.0015]),
            )],
        ),
        "tangent/small-cone-widened-a-hundredth-cut" => then(
            cone_at([0.0; 3], [0.0007575, 0.0], 0.0015),
            vec![(Cut, cone_at([0.0; 3], [0.00075, 0.0], 0.0015))],
        ),
        "scale/balls-united-tens-of-metres-across" => then(
            ball([0.0; 3], 50000.0),
            vec![(Join, ball([20000.0, 30000.0, 60000.0], 40000.0))],
        ),
        "scale/balls-united-a-million-from-the-origin" => then(
            ball([600_000.0, -800_000.0, 0.0], 5.0),
            vec![(Join, ball([600_002.0, -799_997.0, 6.0], 4.0))],
        ),
        "scale/micron-balls-united" => then(
            ball([0.0; 3], 0.005),
            vec![(Join, ball([0.002, 0.003, 0.006], 0.004))],
        ),
        "scale/micron-cylinders-crossed" => then(
            along([-0.01, 0.0, 0.0], ex, 0.003, 0.02),
            vec![(Common, along([0.0, -0.01, 0.0], ey, 0.003, 0.02))],
        ),
        "scale/cylinders-crossed-a-million-from-the-origin" => {
            let c = [600_000.0, -800_000.0, 0.0];
            let from = |u: [f64; 3]| [c[0] - 10.0 * u[0], c[1] - 10.0 * u[1], c[2] - 10.0 * u[2]];
            let u1 = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
            let u2 = [3.0 / 7.0, -6.0 / 7.0, 2.0 / 7.0];
            then(
                along(from(u1), u1, 3.0, 20.0),
                vec![(Common, along(from(u2), u2, 3.0, 20.0))],
            )
        }
        _ => return None,
    })
}

// ---------------------------------------------------------------------------------------
// scx

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn scx_frame(f: &TFrame) -> Result<Frame, String> {
    Frame::new(
        XP3::new(f.origin[0], f.origin[1], f.origin[2]),
        XV3::new(f.z[0], f.z[1], f.z[2]),
        XV3::new(f.x[0], f.x[1], f.x[2]),
    )
    .ok_or_else(|| "frame".to_string())
}

fn scx_segment(s: &Seg) -> Result<scx_planar::Segment, String> {
    match *s {
        Seg::Line { start, end } => Ok(scx_planar::Segment::line(XP2::from(start), XP2::from(end))),
        Seg::Arc { .. } => Err("arc profile has no recipe here".to_string()),
    }
}

fn scx_part(p: &Part, doc: Document) -> Result<Brep, String> {
    let f = scx_frame(&p.frame)?;
    let by = |e: scx_make::MakeError| e.name().to_string();
    match &p.shape {
        Shape::Block { size } => block(&f, size.map(mm), &mut PlainCx::new().cx(&doc))
            .map(|m| m.body)
            .map_err(by),
        Shape::Cylinder { radius, height } => {
            cylinder(&f, mm(*radius), mm(*height), &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(by)
        }
        Shape::Cone { radii, height } => {
            cone(&f, radii.map(mm), mm(*height), &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(by)
        }
        Shape::Sphere { radius } => sphere(&f, mm(*radius), &mut PlainCx::new().cx(&doc))
            .map(|m| m.body)
            .map_err(by),
        Shape::Torus { major, minor } => {
            torus(&f, mm(*major), mm(*minor), &mut PlainCx::new().cx(&doc))
                .map(|m| m.body)
                .map_err(by)
        }
        Shape::Extrusion {
            outer,
            holes,
            height,
        } => {
            let outer = outer
                .iter()
                .map(scx_segment)
                .collect::<Result<Vec<_>, _>>()?;
            let holes = holes
                .iter()
                .map(|h| h.iter().map(scx_segment).collect::<Result<Vec<_>, _>>())
                .collect::<Result<Vec<_>, _>>()?;
            let region = scx_planar::Region::new(outer, holes, doc.resolution())
                .map_err(|_| "region".to_string())?;
            extrude(
                &region,
                &f,
                Span::new(mm(0.0), mm(*height)),
                &mut PlainCx::new().cx(&doc),
            )
            .map(|m| m.body)
            .map_err(by)
        }
    }
}

fn scx_op(o: Op) -> BooleanOp {
    match o {
        Op::Union => BooleanOp::Union,
        Op::Intersection => BooleanOp::Intersect,
        Op::Difference => BooleanOp::Subtract,
    }
}

fn scx_build(r: &Recipe) -> Result<Brep, String> {
    scx_build_under(r, None)
}

/// The recipe with every operand carried by `map` before the Booleans.
fn scx_build_under(r: &Recipe, map: Option<&Map>) -> Result<Brep, String> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let part = |p: &Part| {
        let b = scx_part(p, doc)?;
        match map {
            Some(m) => relations::moved(&b, m),
            None => Ok(b),
        }
    };
    let mut body = part(&r.base)?;
    for s in &r.steps {
        let tool = part(&s.tool)?;
        let settings = Settings::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        body = boolean(&body, &tool, scx_op(s.op), &mut cx)
            .map(|d| d.body)
            .map_err(|e| e.name().to_string())?;
    }
    Ok(body)
}

fn scx_measure(b: &Brep) -> Result<(f64, f64), String> {
    let acc = scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| format!("mass:{e:?}"))?;
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let v = scx_mass::volume(b, acc, &mut scratch, &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("mass:{e:?}"))?;
    let a = scx_mass::area(b, acc, &mut scratch, &mut Budget::unlimited(), &stop)
        .map_err(|e| format!("mass:{e:?}"))?;
    Ok((v.value, a.value))
}

// ---------------------------------------------------------------------------------------
// The pin

fn pin_run(r: &Recipe) -> Result<(f64, f64), String> {
    let mut k = slice_cases::pin_kernel();
    let mut acc = slice_cases::pin_part(&mut k, &r.base).ok_or("refused")?;
    for s in &r.steps {
        let tool = slice_cases::pin_part(&mut k, &s.tool).ok_or("refused")?;
        acc = slice_cases::pin_step(&mut k, acc, tool, s.op).ok_or("refused")?;
    }
    let v = pin_mass::brep_volume_default(&k, &mut acc, ACCURACY).map_err(|_| "mass")?;
    let a = pin_mass::brep_area(&k, &mut acc, ACCURACY).map_err(|_| "mass")?;
    Ok((v, a))
}

// ---------------------------------------------------------------------------------------
// Outcomes

#[derive(Debug, Clone, PartialEq)]
enum Outcome {
    Built,
    Refused(String),
    Wrong(String),
    /// A variant off the grade but whose volume is within the resolution times the faces'
    /// area of the truth (`MR1w`, ruled 11-30), whether or not the case itself builds: a sliver
    /// thinner than the resolution joined to solid, kept as `CO8` rules. Counted on its own,
    /// neither built nor wrong.
    Within(String),
}

impl Outcome {
    fn tag(&self) -> &'static str {
        match self {
            Outcome::Built => "built",
            Outcome::Refused(_) => "refused",
            Outcome::Wrong(_) => "wrong",
            Outcome::Within(_) => "within",
        }
    }

    fn detail(&self) -> String {
        match self {
            Outcome::Built => String::new(),
            Outcome::Refused(s) | Outcome::Wrong(s) | Outcome::Within(s) => s.clone(),
        }
    }
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs().max(f64::MIN_POSITIVE)
}

/// Built within the grade, else wrong with both errors; a refusal keeps its name.
fn grade(got: Result<(f64, f64), String>, vol: f64, area: f64) -> Outcome {
    grade_within(got, vol, area, 0.0)
}

/// How far the map may have moved a point of `b` by rounding: `4 ε` of the largest
/// coordinate of its box (as [`Map::rounding`]); 0 for an empty body.
fn input_rounding(b: &Brep) -> f64 {
    b.bounding_box().map_or(0.0, |x| {
        let (lo, hi) = (x.min(), x.max());
        let m = [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
            .into_iter()
            .fold(0.0_f64, |m, c| m.max(c.abs()));
        4.0 * f64::EPSILON * m
    })
}

/// [`grade`] with `slack` added to the volume's allowed error (absolute, mm³).
fn grade_within(got: Result<(f64, f64), String>, vol: f64, area: f64, slack: f64) -> Outcome {
    match got {
        Err(name) => Outcome::Refused(name),
        Ok((v, a)) => {
            let (ev, ea) = (rel(v, vol), rel(a, area));
            if (v - vol).abs() <= TOL * vol.abs() + slack && ea <= TOL {
                Outcome::Built
            } else {
                Outcome::Wrong(format!("dV={ev:.1e} dA={ea:.1e}"))
            }
        }
    }
}

fn group(id: &str) -> &str {
    id.split('/').next().unwrap_or(id)
}

#[derive(Default)]
struct Tally {
    cases: usize,
    no_truth: usize,
    no_recipe: usize,
    scx: BTreeMap<&'static str, usize>,
    pin: BTreeMap<&'static str, usize>,
    listed: Vec<String>,
    why: BTreeMap<&'static str, Vec<String>>,
}

struct Args {
    cache: Option<PathBuf>,
    out: Option<PathBuf>,
    no_pin: bool,
    variants: bool,
    groups: Vec<String>,
}

fn parse_args(args: impl IntoIterator<Item = String>) -> Result<Args, String> {
    let mut a = Args {
        cache: None,
        out: None,
        no_pin: false,
        variants: false,
        groups: Vec::new(),
    };
    let mut it = args.into_iter();
    while let Some(arg) = it.next() {
        match arg.as_str() {
            "--cache" => a.cache = Some(it.next().ok_or("--cache needs a value")?.into()),
            "--out" => a.out = Some(it.next().ok_or("--out needs a value")?.into()),
            "--no-pin" => a.no_pin = true,
            "--variants" => a.variants = true,
            s if s.starts_with("--") => return Err(format!("unknown option {s}")),
            _ => a.groups.push(arg),
        }
    }
    Ok(a)
}

/// Runs `f` on its own thread and gives up on it after the deadline (a hang is a refusal named
/// `timeout`; the thread is left behind and the process ends without it).
fn timed(
    f: impl FnOnce() -> Result<(f64, f64), String> + Send + 'static,
) -> Result<(f64, f64), String> {
    let (tx, rx) = std::sync::mpsc::channel();
    let spawned = std::thread::Builder::new()
        .stack_size(256 << 20)
        .spawn(move || {
            let _ = tx.send(f());
        });
    if spawned.is_err() {
        return Err("thread".to_string());
    }
    rx.recv_timeout(std::time::Duration::from_secs(120))
        .unwrap_or_else(|_| Err("timeout".to_string()))
}

fn run() -> Result<(), String> {
    let args = parse_args(std::env::args().skip(1))?;
    let cache = args
        .cache
        .or_else(|| std::env::var_os("SCX_BBENCH_DIR").map(PathBuf::from))
        .ok_or(
            "--cache (or SCX_BBENCH_DIR) must name a brep-bench checkout at the manifest's commit",
        )?;
    let rows = parse_manifest(MANIFEST)?;
    let mut tsv = String::from("id\tgroup\tscx\tscx_detail\tpin\tpin_detail\n");
    let mut groups: BTreeMap<String, Tally> = BTreeMap::new();
    let maps = if args.variants {
        relations::wide_maps()
    } else {
        Vec::new()
    };
    let mut by_map: BTreeMap<&'static str, BTreeMap<&'static str, usize>> = BTreeMap::new();
    let mut findings = Vec::new();
    for row in &rows {
        if std::path::Path::new(&row.id)
            .extension()
            .is_some_and(|e| e == "gz")
        {
            continue;
        }
        if !args.groups.is_empty()
            && !args
                .groups
                .iter()
                .any(|g| row.id == *g || group(&row.id) == g.as_str())
        {
            continue;
        }
        // The file as fetched must be the file the manifest hashed.
        let path = cache.join("cases").join(format!("{}.md", row.id));
        let bytes = std::fs::read(&path).map_err(|e| format!("{}: {e}", row.id))?;
        let got = hex(&Sha256::digest(&bytes));
        if got != row.sha256 {
            return Err(format!(
                "{}: hash {got} is not the manifest's {}",
                row.id, row.sha256
            ));
        }
        let t = groups.entry(group(&row.id).to_string()).or_default();
        t.cases += 1;
        let (Some(vol), Some(area)) = (row.volume, row.area) else {
            t.no_truth += 1;
            let _ = row.settled;
            continue;
        };
        let (scx, pin) = if let Some(r) = recipe(&row.id) {
            let scx = grade(scx_build(&r).and_then(|b| scx_measure(&b)), vol, area);
            let pin = (!args.no_pin).then(|| grade(pin_run(&r), vol, area));
            (scx, pin)
        } else if let Some(look) = offset_cases::lookup(&row.id) {
            match look {
                offset_cases::Lookup::Case(case) => {
                    eprintln!("running {}", row.id);
                    let case = std::sync::Arc::new(case);
                    let c1 = case.clone();
                    let got =
                        timed(move || offset_cases::scx_run(&c1).and_then(|b| scx_measure(&b)));
                    let scx = grade(got, vol, area);
                    let pin = (!args.no_pin).then(|| {
                        let c2 = case.clone();
                        grade(timed(move || offset_cases::pin_run(&c2)), vol, area)
                    });
                    (scx, pin)
                }
                offset_cases::Lookup::No(why) => {
                    t.no_recipe += 1;
                    t.why.entry(why).or_default().push(row.id.clone());
                    continue;
                }
            }
        } else if let Some(look) = edit_cases::lookup(&row.id) {
            match look {
                edit_cases::Lookup::Case(case) => {
                    eprintln!("running {}", row.id);
                    let case = std::sync::Arc::new(case);
                    let c1 = case.clone();
                    let got = timed(move || edit_cases::scx_run(&c1).and_then(|b| scx_measure(&b)));
                    let scx = grade(got, vol, area);
                    let pin = (!args.no_pin && case.has_pin()).then(|| {
                        let c2 = case.clone();
                        grade(timed(move || edit_cases::pin_run(&c2)), vol, area)
                    });
                    (scx, pin)
                }
                edit_cases::Lookup::No(why) => {
                    t.no_recipe += 1;
                    t.why.entry(why).or_default().push(row.id.clone());
                    continue;
                }
            }
        } else if let Some(swept_cases::Lookup::Case(case)) = swept_cases::lookup(&row.id) {
            // the pin has no whole-body sweep: its side is not run
            eprintln!("running {}", row.id);
            let case = std::sync::Arc::new(case);
            let got = timed(move || swept_cases::scx_run(&case).and_then(|b| scx_measure(&b)));
            (grade(got, vol, area), None)
        } else if let Some(look) = shell_cases::lookup(&row.id) {
            match look {
                shell_cases::Lookup::Case(case) => {
                    eprintln!("running {}", row.id);
                    let case = std::sync::Arc::new(case);
                    let c1 = case.clone();
                    let got =
                        timed(move || shell_cases::scx_run(&c1).and_then(|b| scx_measure(&b)));
                    let scx = grade(got, vol, area);
                    let pin = (!args.no_pin).then(|| {
                        let c2 = case.clone();
                        grade(timed(move || shell_cases::pin_run(&c2)), vol, area)
                    });
                    (scx, pin)
                }
                shell_cases::Lookup::No(why) => {
                    t.no_recipe += 1;
                    t.why.entry(why).or_default().push(row.id.clone());
                    continue;
                }
            }
        } else {
            match blend_cases::lookup(&row.id) {
                Some(blend_cases::Lookup::Plan(plan)) => {
                    eprintln!("running {}", row.id);
                    let plan = std::sync::Arc::new(plan);
                    let p1 = plan.clone();
                    let got =
                        timed(move || blend_cases::scx_run(&p1).and_then(|b| scx_measure(&b)));
                    let scx = grade(got, vol, area);
                    let pin = (!args.no_pin).then(|| {
                        let p2 = plan.clone();
                        grade(timed(move || blend_cases::pin_run(&p2)), vol, area)
                    });
                    (scx, pin)
                }
                Some(blend_cases::Lookup::No(why)) => {
                    t.no_recipe += 1;
                    t.why.entry(why).or_default().push(row.id.clone());
                    continue;
                }
                None => {
                    t.no_recipe += 1;
                    continue;
                }
            }
        };
        *t.scx.entry(scx.tag()).or_default() += 1;
        if let Some(p) = &pin {
            *t.pin.entry(p.tag()).or_default() += 1;
        }
        let pin_tag = pin.as_ref().map_or("-", Outcome::tag);
        let pin_detail = pin.as_ref().map_or_default(Outcome::detail);
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            group(&row.id),
            scx.tag(),
            scx.detail(),
            pin_tag,
            pin_detail
        );
        // Variants of the recipe cases (the blend cases are Open, research 74 §80).
        let recipe_cases = recipe(&row.id).map_or(&[][..], |_| &maps[..]);
        for m in recipe_cases {
            let Some(r) = recipe(&row.id) else { break };
            let s = m.scale;
            let got = scx_build_under(&r, Some(m))
                .and_then(|b| scx_measure(&b).map(|va| (va, input_rounding(&b))));
            let v = match got {
                Ok(((gv, ga), d)) => {
                    let slack = d * area * s * s;
                    let (want_v, want_a) = (vol * s * s * s, area * s * s);
                    match grade_within(Ok((gv, ga)), want_v, want_a, slack) {
                        Outcome::Wrong(d)
                            if (gv - want_v).abs()
                                <= Resolution::DEFAULT.zone().mm() * want_a.max(ga) + slack =>
                        {
                            Outcome::Within(d)
                        }
                        o => o,
                    }
                }
                Err(e) => grade(Err(e), vol, area),
            };
            *by_map
                .entry(m.name)
                .or_default()
                .entry(v.tag())
                .or_default() += 1;
            let _ = writeln!(
                tsv,
                "{} {}\t{}\t{}\t{}\t-\t",
                row.id,
                m.name,
                group(&row.id),
                v.tag(),
                v.detail()
            );
            if scx == Outcome::Built && v != Outcome::Built {
                findings.push(format!("{} {}: {} {}", row.id, m.name, v.tag(), v.detail()));
            } else if scx != Outcome::Built && matches!(v, Outcome::Within(_)) {
                findings.push(format!(
                    "{} {}: {} {} (untransformed: {} {})",
                    row.id,
                    m.name,
                    v.tag(),
                    v.detail(),
                    scx.tag(),
                    scx.detail()
                ));
            }
        }
        if scx != Outcome::Built {
            t.listed
                .push(format!("{} {} {}", row.id, scx.tag(), scx.detail()));
        }
    }
    if let Some(out) = &args.out {
        std::fs::write(out, &tsv).map_err(|e| format!("{}: {e}", out.display()))?;
    }
    println!(
        "group\tcases\tno_truth\tno_recipe\tscx(built/refused/wrong)\tpin(built/refused/wrong)"
    );
    let n = |m: &BTreeMap<&'static str, usize>, k: &str| m.get(k).copied().unwrap_or(0);
    let mut total = Tally::default();
    for (g, t) in &groups {
        println!(
            "{g}\t{}\t{}\t{}\t{}/{}/{}\t{}/{}/{}",
            t.cases,
            t.no_truth,
            t.no_recipe,
            n(&t.scx, "built"),
            n(&t.scx, "refused"),
            n(&t.scx, "wrong"),
            n(&t.pin, "built"),
            n(&t.pin, "refused"),
            n(&t.pin, "wrong"),
        );
        total.cases += t.cases;
        total.no_truth += t.no_truth;
        total.no_recipe += t.no_recipe;
    }
    println!(
        "total\t{}\t{}\t{}",
        total.cases, total.no_truth, total.no_recipe
    );
    for (g, t) in &groups {
        for l in &t.listed {
            println!("not built [{g}] {l}");
        }
    }
    for (g, t) in &groups {
        for (why, ids) in &t.why {
            println!("no recipe [{g}] {why}: {}", ids.join(", "));
        }
    }
    for (m, t) in &by_map {
        println!(
            "variant {m}: built {} refused {} within {} wrong {}",
            n(t, "built"),
            n(t, "refused"),
            n(t, "within"),
            n(t, "wrong")
        );
    }
    for f in &findings {
        println!("variant finding {f}");
    }
    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("bbench: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn manifest_parses_and_every_row_has_a_licence() {
        let rows = parse_manifest(MANIFEST).unwrap();
        assert!(rows.len() > 590);
        let mut ids: Vec<&str> = rows.iter().map(|r| r.id.as_str()).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), rows.len());
    }

    #[test]
    fn manifest_holds_no_copyleft_or_noncommercial_licence() {
        for line in MANIFEST.lines().filter(|l| !l.starts_with('#')).skip(1) {
            let lic = line.split('\t').nth(4).unwrap_or("");
            for bad in ["GPL", "NC", "ND", "SA", "terms of service"] {
                assert!(!lic.contains(bad), "{line}");
            }
        }
    }

    #[test]
    fn every_recipe_names_a_manifest_case_with_truth() {
        let rows = parse_manifest(MANIFEST).unwrap();
        for id in [
            "primitives/box",
            "boolean/napkin-ring",
            "boolean/drilled-plate",
        ] {
            let row = rows.iter().find(|r| r.id == id).unwrap();
            assert!(row.volume.is_some() && row.area.is_some(), "{id}");
            assert!(recipe(id).is_some(), "{id}");
        }
    }

    #[test]
    fn every_shell_and_thicken_case_has_a_recipe_or_a_reason() {
        let rows = parse_manifest(MANIFEST).unwrap();
        let mut n = 0;
        for row in rows
            .iter()
            .filter(|r| matches!(group(&r.id), "shell" | "thicken"))
        {
            assert!(row.volume.is_some() && row.area.is_some(), "{}", row.id);
            assert!(shell_cases::lookup(&row.id).is_some(), "{}", row.id);
            n += 1;
        }
        assert_eq!(n, 75);
    }

    #[test]
    fn every_offset_case_has_a_recipe_or_a_reason() {
        let rows = parse_manifest(MANIFEST).unwrap();
        let mut n = 0;
        for row in rows.iter().filter(|r| group(&r.id) == "offset") {
            // the one unsettled row has no truth and is counted, not graded
            assert!(
                (row.volume.is_some() && row.area.is_some()) || !row.settled,
                "{}",
                row.id
            );
            match offset_cases::lookup(&row.id) {
                Some(offset_cases::Lookup::No(why)) => assert_ne!(why, "no recipe", "{}", row.id),
                Some(offset_cases::Lookup::Case(_)) => {}
                None => panic!("{}", row.id),
            }
            n += 1;
        }
        assert_eq!(n, 63);
    }

    #[test]
    fn every_edit_draft_sweep_and_loft_case_has_a_recipe_or_a_reason() {
        let rows = parse_manifest(MANIFEST).unwrap();
        let mut n = 0;
        for row in rows
            .iter()
            .filter(|r| matches!(group(&r.id), "edit" | "draft" | "sweep" | "loft"))
        {
            assert!(row.volume.is_some() && row.area.is_some(), "{}", row.id);
            match edit_cases::lookup(&row.id) {
                Some(edit_cases::Lookup::No(why)) => {
                    assert_ne!(why, "no recipe", "{}", row.id);
                }
                Some(edit_cases::Lookup::Case(_)) => {}
                None => panic!("{}", row.id),
            }
            n += 1;
        }
        assert_eq!(n, 90);
    }

    #[test]
    fn scx_builds_and_measures_a_box_to_the_manifest_truth() {
        let rows = parse_manifest(MANIFEST).unwrap();
        let row = rows.iter().find(|r| r.id == "primitives/box").unwrap();
        let r = recipe(&row.id).unwrap();
        let got = scx_build(&r).and_then(|b| scx_measure(&b));
        assert_eq!(
            grade(got, row.volume.unwrap(), row.area.unwrap()),
            Outcome::Built
        );
    }
}
