// Written for solidcorex. Apache-2.0.
//! scx#417: which side of its loops a face on a ball or a ring is. A closed surface has no
//! outside of its own, so a rim bounds a patch and, run the other way, all the rest; the reader
//! must take the side the file means, whichever way the sphere's axes point, wherever the file
//! starts the loop, and with the cut a hair off the edge it is given. Where nothing in the file
//! settles the side, a face turned over with its shell has a note that says so. A point at no pole bounds
//! nothing. Every volume is a closed form, or a figure integrated on its own.

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::fmt::Write as _;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Document, UseGeom};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_step::{Built, Note, ReadOptions, SolidOrSheet, import};
use scx_surface::Surface;

use super::{measured, run, text};

const CLIPPED: &str = include_str!("../data/ball_through_hole_and_flat_axes_turned.step");
const BESIDE: &str = include_str!("../data/ball_through_hole_beside_flat_axes_turned.step");
const SEVERAL: &str = include_str!("../data/ball_through_hole_seams_in_two_and_three_edges.step");
const TO_A_POLE: &str = include_str!("../data/ball_two_flats_seam_runs_on_to_a_pole.step");
const TWO_HOLES: &str = include_str!("../data/ball_two_holes_one_touching_the_seam.step");
const RING: &str = include_str!("../data/torus_ring_flat_one_loop.step");

/// A cap of height `h` of a ball of radius `r`.
fn cap(r: f64, h: f64) -> f64 {
    PI * h * h * (3.0 * r - h) / 3.0
}

/// The height of the cap of a ball of radius `r` whose rim has radius `rim`.
fn height(r: f64, rim: f64) -> f64 {
    r - (r * r - rim * rim).sqrt()
}

/// A ball of radius `r` less a hole of radius `hole` through its middle.
fn holed(r: f64, hole: f64) -> f64 {
    let inner = r * r - hole * hole;
    4.0 / 3.0 * PI * inner * inner.sqrt()
}

/// The ball of radius 25 of the first file, less its hole and the cap past its flat. The two
/// overlap, since the flat clips the hole's end: scx#417 gives 41363.564, the hole and the cap
/// each taken off whole, and the 0.192204 mm³ that takes off twice are added back here. Of each
/// line along the hole at `x` along the flat's lean and `y` across it, the length from the ball's
/// lower end to the flat lies in both; over `y` that is a closed form, over `x` a sum.
fn clipped() -> f64 {
    let (r, hole) = (25.0_f64, 7.5_f64);
    // The flat's normal and a point of it, as the file has them.
    let n = Vec3::new(
        0.750_390_373_604_611_4,
        -0.656_299_601_214_412_4,
        0.078_645_538_000_164_13,
    );
    let at = Vec3::new(
        -6.914_096_902_392_889,
        6.047_144_525_589_587,
        -0.724_639_987_133_509,
    );
    let (d, lean) = (at.dot(n), fmath::hypot(n.x, n.y));
    let steps = 200_000_u32;
    let mut both = 0.0;
    for i in 0..steps {
        // x = hole sin(t), so the disc's ends are taken as well as its middle.
        let (sin, cos) = fmath::sin_cos(PI * ((f64::from(i) + 0.5) / f64::from(steps) - 0.5));
        let x = hole * sin;
        let (flat, over) = ((d - lean * x) / n.z, r * r - x * x);
        // As far across as the flat stands above the ball's lower end, within the hole.
        let across = if flat < 0.0 {
            over - flat * flat
        } else {
            f64::INFINITY
        };
        let y = across.max(0.0).min(hole * hole - x * x).sqrt();
        assert!(
            y == 0.0 || flat * flat <= over - y * y,
            "the flat leaves the ball"
        );
        let chord = y * (over - y * y).sqrt() + over * fmath::asin(y / over.sqrt());
        both += (2.0 * flat * y + chord) * hole * cos;
    }
    holed(r, hole) - cap(r, r + d) + both * PI / f64::from(steps)
}

/// The four files of scx#417 with their volumes.
fn balls() -> [(&'static str, &'static str, f64); 4] {
    [
        ("a flat that clips the hole", CLIPPED, clipped()),
        (
            "a flat beside the hole",
            BESIDE,
            holed(1.0, 0.3) - cap(1.0, 0.519),
        ),
        (
            "seams in two and three edges",
            SEVERAL,
            holed(12.5, 8.863_207_988_483_653) - cap(12.5, height(12.5, 3.831_889_813_993_873_5)),
        ),
        (
            "a seam that runs on to a pole",
            TO_A_POLE,
            4.0 / 3.0 * PI
                - cap(1.0, height(1.0, 0.554_008_826_270_140_4))
                - cap(1.0, height(1.0, 0.827_923_964_440_615_7)),
        ),
    ]
}

/// What a file reads to: its one body, or why it has none.
fn try_read(text: &str) -> Result<Built, String> {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).map_err(|e| format!("{e}"))?;
    if let Some(u) = imp.unbuilt.first() {
        return Err(format!("not built: {} ({})", u.why, u.why.name()));
    }
    let mut built = imp.built;
    match (built.pop(), built.is_empty()) {
        (Some(b), true) => Ok(b),
        _ => Err("not one body".to_owned()),
    }
}

/// What is wrong with the body `text` reads to, which should be one sound solid of `volume`
/// within `within` mm³, with no face and no shell turned over.
fn fault(text: &str, volume: f64, within: f64) -> Option<String> {
    let b = match try_read(text) {
        Ok(b) => b,
        Err(e) => return Some(e),
    };
    let (v, _) = measured(&b.body);
    let turned = |n: &Note| matches!(n, Note::TurnedFace { .. } | Note::TurnedShell { .. });
    let sound = b.kind == SolidOrSheet::Solid
        && b.findings.list.is_empty()
        && !b.notes.iter().any(turned)
        && (v - volume).abs() <= within;
    (!sound).then(|| {
        format!(
            "{:?} of {v} for {volume}, findings {:?}, notes {:?}",
            b.kind, b.findings.list, b.notes
        )
    })
}

/// Asserts each case reads sound ([`fault`]), naming all that do not.
fn all_sound(cases: impl IntoIterator<Item = (String, String, f64, f64)>) {
    let failed: Vec<String> = cases
        .into_iter()
        .filter_map(|(what, text, volume, within)| {
            fault(&text, volume, within).map(|f| format!("{what}: {f}"))
        })
        .collect();
    assert!(
        failed.is_empty(),
        "{} failed:\n{}",
        failed.len(),
        failed.join("\n")
    );
}

/// The figure `volume` holds to: a millionth of it.
fn millionth(volume: f64) -> f64 {
    1e-6 * volume
}

/// The entity a line `#id=...` of a file defines.
fn line_of(text: &str, id: &str) -> String {
    let head = format!("#{id}=");
    text.lines()
        .find(|l| l.starts_with(&head))
        .unwrap()
        .to_owned()
}

/// `text` with the axes of its sphere along `z` and `x`.
fn with_axes(text: &str, z: Vec3, x: Vec3) -> String {
    let sphere = text
        .lines()
        .find(|l| l.contains("=SPHERICAL_SURFACE("))
        .unwrap();
    let axes = sphere.split('#').nth(2).unwrap().split(',').next().unwrap();
    let placed = line_of(text, axes);
    let mut refs = placed.split('#').skip(2);
    let origin = refs.next().unwrap().trim_end_matches(',');
    let dir = |d: Vec3| format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z);
    let new = format!(
        "#{axes}=AXIS2_PLACEMENT_3D('',#{origin},#990001,#990002);\n#990001={};\n#990002={};",
        dir(z),
        dir(x)
    );
    text.replace(&placed, &new)
}

/// 24 directions spread evenly over the ball, each with an x axis square to it.
fn directions() -> Vec<(Vec3, Vec3)> {
    (0..24)
        .map(|k| {
            let c = 1.0 - (2.0 * f64::from(k) + 1.0) / 24.0;
            let s = (1.0 - c * c).sqrt();
            let (t, u) = fmath::sin_cos(2.4 * f64::from(k));
            (Vec3::new(s * u, s * t, c), Vec3::new(c * u, c * t, -s))
        })
        .collect()
}

/// The line of `text` that defines `id`, and what it refers to.
fn refers<'a>(text: &'a str, id: &str) -> (&'a str, Vec<&'a str>) {
    let head = format!("#{id}=");
    let l = text.lines().find(|l| l.starts_with(&head)).unwrap();
    let digits = |s: &'a str| s.split(|c: char| !c.is_ascii_digit()).next().unwrap();
    (l, l.split('#').skip(2).map(digits).collect())
}

/// The bounds of the ball's face in `text`.
fn ball_bounds(text: &str) -> Vec<&str> {
    let faces = text.lines().filter(|l| l.contains("=ADVANCED_FACE("));
    let ball = faces
        .map(|l| refers(text, l[1..].split('=').next().unwrap()).1)
        .find(|r| {
            refers(text, r[r.len() - 1])
                .0
                .contains("=SPHERICAL_SURFACE(")
        })
        .unwrap();
    ball[..ball.len() - 1]
        .iter()
        .map(|bound| refers(text, bound).0)
        .collect()
}

/// The uses of the longest loop of the ball's face in `text`, as the file lists them.
fn longest_loop(text: &str) -> &str {
    ball_bounds(text)
        .into_iter()
        .map(|b| refers(text, refers(text, &b[1..b.find('=').unwrap()]).1[0]).0)
        .map(|l| l.split_once("',(").unwrap().1.split(')').next().unwrap())
        .max_by_key(|l| l.matches('#').count())
        .unwrap()
}

fn turned_every_way(k: usize) {
    let (what, text, volume) = balls()[k];
    all_sound(directions().into_iter().enumerate().map(|(i, (z, x))| {
        let what = format!("{what}, axes {i} along {z:?}");
        (what, with_axes(text, z, x), volume, millionth(volume))
    }));
}

fn started_everywhere(k: usize) {
    let (what, text, volume) = balls()[k];
    let list = longest_loop(text);
    let mut uses: Vec<&str> = list.split(',').collect();
    all_sound((0..uses.len()).map(|start| {
        let shifted = text.replace(list, &uses.join(","));
        uses.rotate_left(1);
        let what = format!("{what}, from use {start}");
        (what, shifted, volume, millionth(volume))
    }));
}

/// The four files as they are written. The first two came in closed as the rest of the ball
/// with no finding, the last two were refused.
#[test]
fn a_ball_whose_rims_are_joined_by_seams_keeps_the_side_the_seams_are_on() {
    all_sound(
        balls().map(|(what, text, volume)| {
            (what.to_owned(), text.to_owned(), volume, millionth(volume))
        }),
    );
}

#[test]
fn the_clipped_ball_is_the_same_whichever_way_its_axes_point() {
    turned_every_way(0);
}

#[test]
fn the_ball_with_a_flat_beside_its_hole_is_the_same_whichever_way_its_axes_point() {
    turned_every_way(1);
}

#[test]
fn the_ball_with_seams_of_several_edges_is_the_same_whichever_way_its_axes_point() {
    turned_every_way(2);
}

#[test]
fn the_ball_with_a_seam_to_a_pole_is_the_same_whichever_way_its_axes_point() {
    turned_every_way(3);
}

#[test]
fn the_same_ball_is_read_wherever_its_loop_starts() {
    for k in 0..4 {
        started_everywhere(k);
    }
}

/// Files that were right before stay so.
#[test]
fn a_ball_with_two_holes_and_a_ring_cut_flat_stay_as_they_were() {
    all_sound([
        (
            "two holes".to_owned(),
            TWO_HOLES.to_owned(),
            3_739.897_664,
            1e-5,
        ),
        (
            "a ring cut flat".to_owned(),
            RING.to_owned(),
            9_738.568_039,
            1e-5,
        ),
    ]);
}

/// SolidCraft's further regression files of balls, rings and drums, right before scx#417 and
/// right still: one sound solid each.
#[test]
fn the_other_regression_files_stay_as_they_were() {
    macro_rules! file {
        ($name:literal, $volume:expr) => {
            (
                $name.to_owned(),
                include_str!(concat!("../data/", $name, ".step")).to_owned(),
                $volume,
                millionth($volume),
            )
        };
    }
    // A 60 x 40 x 20 block with a hole of radius 5.
    let block = 60.0 * 40.0 * 20.0 - PI * 25.0 * 20.0;
    // The part past x = 5 of an ellipse of half axes 10 and 6, 5 high.
    let segment = 5.0 * 60.0 * (PI / 3.0 - 3.0_f64.sqrt() / 4.0);
    all_sound([
        file!("bar_stepped_end_sloped", 1997.5 * PI + 200.0 / 3.0),
        file!("block_hole_two_half_arc_rims", block),
        file!("block_hole_two_half_arc_rims_reversed", block),
        file!("block_vertex_off_its_edges", 24000.0),
        file!("elliptic_ring_ends_a_rounding_apart", 132.398_945_298),
        file!("elliptic_ring_seam_opposite_spline_start", 3.6 * PI * PI),
        file!(
            "elliptic_ring_seam_opposite_spline_start_above",
            3.6 * PI * PI
        ),
        file!(
            "elliptic_ring_stretched_ends_a_rounding_apart",
            44.484_154_720
        ),
        file!("elliptic_segment", segment),
    ]);
    // Its volume is known to four places.
    let tiny = include_str!("../data/tiny_rounds_stepped_bar.step");
    assert_eq!(fault(tiny, 8.0116, 5e-5), None);
}

/// A STEP file written entity by entity: one solid in millimetres, its uncertainty stated.
struct Part {
    s: String,
    n: u32,
    faces: Vec<u32>,
    voids: Vec<u32>,
}

impl Part {
    fn new() -> Self {
        Self {
            s: String::new(),
            n: 0,
            faces: Vec::new(),
            voids: Vec::new(),
        }
    }

    fn add(&mut self, entity: &str) -> u32 {
        self.n += 1;
        writeln!(self.s, "#{}={entity};", self.n).unwrap();
        self.n
    }

    fn point(&mut self, p: Vec3) -> u32 {
        self.add(&format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p.x, p.y, p.z
        ))
    }

    fn axes(&mut self, o: Vec3, z: Vec3, x: Vec3) -> u32 {
        let o = self.point(o);
        let [z, x] =
            [z, x].map(|d| self.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z)));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn vertex(&mut self, p: Vec3) -> u32 {
        let p = self.point(p);
        self.add(&format!("VERTEX_POINT('',#{p})"))
    }

    /// A whole circle about `z` from its point along `x`.
    fn circle(&mut self, o: Vec3, z: Vec3, x: Vec3, r: f64) -> u32 {
        let v = self.vertex(o + x * r);
        let a = self.axes(o, z, x);
        let c = self.add(&format!("CIRCLE('',#{a},{r:?})"));
        self.add(&format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
    }

    /// A bound of one edge.
    fn bound(&mut self, edge: u32, forward: bool) -> u32 {
        self.marked(edge, forward, false)
    }

    /// A bound of one edge, marked as the face's `outer` one or not.
    fn marked(&mut self, edge: u32, forward: bool, outer: bool) -> u32 {
        self.round(&[(edge, forward)], outer)
    }

    /// An arc about `z` between two vertices, on the circle whose angle starts at `x`.
    fn arc(&mut self, ends: [u32; 2], (o, z, x): (Vec3, Vec3, Vec3), r: f64) -> u32 {
        let a = self.axes(o, z, x);
        let c = self.add(&format!("CIRCLE('',#{a},{r:?})"));
        self.between(ends, c)
    }

    fn line(&mut self, ends: [u32; 2], from: Vec3, to: Vec3) -> u32 {
        let o = self.point(from);
        let d = to - from;
        let d = self.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z));
        let v = self.add(&format!("VECTOR('',#{d},1.)"));
        let l = self.add(&format!("LINE('',#{o},#{v})"));
        self.between(ends, l)
    }

    fn between(&mut self, [a, b]: [u32; 2], curve: u32) -> u32 {
        self.add(&format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"))
    }

    /// A bound of `uses`, each an edge and whether it is run forward.
    fn round(&mut self, uses: &[(u32, bool)], outer: bool) -> u32 {
        let uses: Vec<String> = uses
            .iter()
            .map(|&(e, forward)| {
                let way = if forward { ".T." } else { ".F." };
                format!(
                    "#{}",
                    self.add(&format!("ORIENTED_EDGE('',*,*,#{e},{way})"))
                )
            })
            .collect();
        let l = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let kind = if outer {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        self.add(&format!("{kind}('',#{l},.T.)"))
    }

    /// A bound of a point.
    fn at_point(&mut self, p: Vec3) -> u32 {
        let v = self.vertex(p);
        self.at_vertex(v)
    }

    fn at_vertex(&mut self, v: u32) -> u32 {
        let l = self.add(&format!("VERTEX_LOOP('',#{v})"));
        self.add(&format!("FACE_BOUND('',#{l},.T.)"))
    }

    fn face(&mut self, bounds: &[u32], surface: u32, same: bool) {
        let bounds: Vec<String> = bounds.iter().map(|b| format!("#{b}")).collect();
        let way = if same { ".T." } else { ".F." };
        let f = self.add(&format!(
            "ADVANCED_FACE('',({}),#{surface},{way})",
            bounds.join(",")
        ));
        self.faces.push(f);
    }

    fn sphere(&mut self, z: Vec3, x: Vec3, r: f64) -> u32 {
        let a = self.axes(Vec3::default(), z, x);
        self.add(&format!("SPHERICAL_SURFACE('',#{a},{r:?})"))
    }

    fn plane(&mut self, o: Vec3, z: Vec3, x: Vec3) -> u32 {
        let a = self.axes(o, z, x);
        self.add(&format!("PLANE('',#{a})"))
    }

    /// A rational spline of degree 2 both ways, of `rows` of points and weights, with each
    /// parameter's multiplicities and knots.
    fn net(&mut self, rows: &[Vec<(Vec3, f64)>], dirs: [(&str, &str); 2]) -> u32 {
        let list = |of: Vec<String>| format!("({})", of.join(","));
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for row in rows {
            points.push(list(
                row.iter()
                    .map(|&(q, _)| format!("#{}", self.point(q)))
                    .collect(),
            ));
            weights.push(list(row.iter().map(|(_, w)| format!("{w:?}")).collect()));
        }
        self.add(&format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,{},.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS({},{},{},{},.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE({})REPRESENTATION_ITEM('')SURFACE())",
            list(points),
            dirs[0].0,
            dirs[1].0,
            dirs[0].1,
            dirs[1].1,
            list(weights)
        ))
    }

    /// The paraboloid z = h + k (r² - x² - y²) as a spline surface over the square of side 12.
    fn paraboloid(&mut self, h: f64, r: f64, k: f64) -> u32 {
        // Its net: each coordinate and its square.
        let net = [(-6.0, 36.0), (0.0, -36.0), (6.0, 36.0)];
        let rows = net.map(|(x, xx)| {
            let row = net.map(|(y, yy)| {
                let at = Vec3::new(x, y, h + k * (r * r - xx - yy));
                format!("#{}", self.point(at))
            });
            format!("({})", row.join(","))
        });
        self.add(&format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(3,3),(0.,1.),(0.,1.),.UNSPECIFIED.)",
            rows.join(",")
        ))
    }

    /// A closed shell of the faces so far.
    fn shell(&mut self) -> u32 {
        let faces: Vec<String> = self.faces.drain(..).map(|f| format!("#{f}")).collect();
        self.add(&format!("CLOSED_SHELL('',({}))", faces.join(",")))
    }

    /// Makes the faces so far a void of the solid, their shell run the other way or not.
    fn void(&mut self, reversed: bool) {
        let shell = self.shell();
        let way = if reversed { ".F." } else { ".T." };
        let void = self.add(&format!("ORIENTED_CLOSED_SHELL('',*,#{shell},{way})"));
        self.voids.push(void);
    }

    fn file(mut self, uncertainty: f64) -> String {
        let shell = self.shell();
        let voids: Vec<String> = self.voids.iter().map(|v| format!("#{v}")).collect();
        let solid = self.add(&if voids.is_empty() {
            format!("MANIFOLD_SOLID_BREP('',#{shell})")
        } else {
            format!("BREP_WITH_VOIDS('',#{shell},({}))", voids.join(","))
        });
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let sr = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let u = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty:?}),#{mm},'distance_accuracy_value','')"
        ));
        let cx = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{u}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{cx})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        )
    }
}

const AXES: [(&str, [f64; 3], [f64; 3]); 3] = [
    ("x", [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ("y", [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
    ("z", [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
];

fn vec(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
const ACROSS: Vec3 = Vec3::new(1.0, 0.0, 0.0);

/// A ball of radius 5 cut flat at z = 3, its sphere's axis along `axis`, the plane written
/// `off` past the rim, each bound marked `outer` or not.
fn cut_ball(axes: (Vec3, Vec3), off: f64, uncertainty: f64, outer: bool) -> String {
    cut_ball_at(axes, (off, 4.0), uncertainty, outer)
}

/// [`cut_ball`] with a rim of radius `rim`, which lies on the ball where that is 4.
fn cut_ball_at(
    (z, x): (Vec3, Vec3),
    (off, rim): (f64, f64),
    uncertainty: f64,
    outer: bool,
) -> String {
    let mut p = Part::new();
    let rim = p.circle(UP * 3.0, UP, ACROSS, rim);
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rim, false, outer);
    p.face(&[b], sphere, true);
    let plane = p.plane(UP * (3.0 + off), UP, ACROSS);
    let b = p.marked(rim, true, outer);
    p.face(&[b], plane, true);
    p.file(uncertainty)
}

/// The cutting plane a hair off the rim the file gives the cut, as other programs round it: the
/// ball less its cap, 448 pi / 3, whichever way the sphere's axes point. With the axis along x or
/// y it came in as the cap, 54.454 mm³, closed and with no finding, where its bound is marked the
/// outer one, and was refused where not. The disc a hair off moves the volume by its area times
/// the offset.
#[test]
fn a_ball_cut_a_hair_off_its_rim_is_the_ball_less_the_cap() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for off in [0.0, 1e-6, -1e-6, 1e-5, -1e-5, 1e-4, -1e-4, 3e-3, -3e-3] {
            for uncertainty in [1e-6, 1e-5, 1e-2] {
                for outer in [true, false] {
                    let volume = 448.0 * PI / 3.0 + 16.0 * PI * off;
                    cases.push((
                        format!(
                            "axis {name}, off {off:?}, uncertainty {uncertainty:?}, outer {outer}"
                        ),
                        cut_ball((vec(z), vec(x)), off, uncertainty, outer),
                        volume,
                        millionth(volume),
                    ));
                }
            }
        }
    }
    all_sound(cases);
}

/// The same ball with a point something touches it at, as a `VERTEX_LOOP` beside its rim: the ball
/// less the cap where the point is on the rest of it, at a pole of the sphere's axes or not; and on
/// the cap that is cut off, which the face does not reach, never a body.
#[test]
fn a_cut_ball_with_a_point_on_it_is_the_ball_less_the_cap() {
    let touched = |axes: [[f64; 3]; 2], off: f64, outer: bool, at: Vec3| {
        let mut p = Part::new();
        let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
        let sphere = p.sphere(vec(axes[0]), vec(axes[1]), 5.0);
        let b = p.marked(rim, false, outer);
        let v = p.vertex(at);
        let l = p.add(&format!("VERTEX_LOOP('',#{v})"));
        let touch = p.add(&format!("FACE_BOUND('',#{l},.T.)"));
        p.face(&[b, touch], sphere, true);
        let plane = p.plane(UP * (3.0 + off), UP, ACROSS);
        let b = p.marked(rim, true, outer);
        p.face(&[b], plane, true);
        p.file(1e-6)
    };
    let volume = 448.0 * PI / 3.0;
    let mut cases = Vec::new();
    let mut built = Vec::new();
    for (name, z, x) in AXES {
        for off in [0.0, 1e-5] {
            for outer in [true, false] {
                let what = format!("axis {name}, off {off:?}, outer {outer}");
                for at in [
                    [0.0, 3.0, -4.0],
                    [0.0, -3.0, -4.0],
                    [4.0, 0.0, -3.0],
                    [-5.0, 0.0, 0.0],
                    [0.0, 5.0, 0.0],
                    [0.0, 0.0, -5.0],
                ] {
                    cases.push((
                        format!("{what}, at {at:?}"),
                        touched([z, x], off, outer, vec(at)),
                        volume + 16.0 * PI * off,
                        millionth(volume),
                    ));
                }
                for at in [[0.0, 0.0, 5.0], [1.4, 0.0, 4.8]] {
                    if try_read(&touched([z, x], off, outer, vec(at))).is_ok() {
                        built.push(format!("{what}, at {at:?}"));
                    }
                }
            }
        }
    }
    assert!(built.is_empty(), "built: {}", built.join("\n"));
    all_sound(cases);
}

/// The same ball with its rim a hair wider or narrower than the ball is there, on the plane and
/// off the ball or off both: the side does not change. The gap is closed by a strip as wide as it.
#[test]
fn a_ball_whose_rim_lies_a_hair_off_it_is_the_ball_less_the_cap() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for wide in [1e-5, -1e-5, 1e-4, -1e-4, 3e-3, -3e-3] {
            for off in [0.0, 1e-4] {
                let volume = 448.0 * PI / 3.0 + 16.0 * PI * off;
                cases.push((
                    format!("axis {name}, {wide:?} wide, off {off:?}"),
                    cut_ball_at((vec(z), vec(x)), (off, 4.0 + wide), 1e-5, true),
                    volume,
                    millionth(volume),
                ));
            }
        }
    }
    all_sound(cases);
}

/// The area of the ring's flat: its height at `y` is the tube's chord there.
fn ring_flat() -> f64 {
    let (reach, steps) = ((625.0_f64 - 529.0).sqrt(), 20_000_u32);
    let sum: f64 = (0..steps)
        .map(|i| {
            let (sin, cos) = fmath::sin_cos(PI * ((f64::from(i) + 0.5) / f64::from(steps) - 0.5));
            let y = reach * sin;
            let off = (529.0 + y * y).sqrt() - 20.0;
            2.0 * (25.0 - off * off).max(0.0).sqrt() * reach * cos
        })
        .sum();
    sum * PI / f64::from(steps)
}

/// The ring cut flat with its plane a hair off the edge, or tilted about the flat's middle: the
/// ring less its cap, moved by the flat's area times the offset. The spline edge lies 1.3e-4 mm
/// off the ring as the file is.
#[test]
fn a_ring_cut_a_hair_off_its_edge_is_the_ring_less_the_cap() {
    let at = line_of(RING, "138");
    let normal = line_of(RING, "139");
    let mut cases = Vec::new();
    for off in [
        1e-6, -1e-6, 5e-6, -5e-6, 1e-5, -1e-5, 1e-4, -1e-4, 3e-3, -3e-3_f64,
    ] {
        cases.push((
            format!("off {off:?}"),
            RING.replace(
                &at,
                &format!("#138=CARTESIAN_POINT('',({:?},0.0,0.0));", 23.0 + off),
            ),
            9_738.568_039 + ring_flat() * off,
            1e-5,
        ));
    }
    for tilt in [1e-6, 1e-5, -1e-5, 1e-4_f64] {
        cases.push((
            format!("tilted {tilt:?}"),
            RING.replace(&normal, &format!("#139=DIRECTION('',(1.0,0.0,{tilt:?}));")),
            9_738.568_039,
            1e-5,
        ));
    }
    all_sound(cases);
}

/// The ring with a second flat, the first turned half round the y axis, `joined` to it by a seam
/// along the outer equator, or apart. `off` moves both planes out.
fn ring_of_two_flats(joined: bool, off: f64) -> String {
    // The first flat, #1 to #143, again from #1001.
    let half: String = RING
        .lines()
        .filter(|l| {
            let id = l
                .strip_prefix('#')
                .and_then(|l| l.split('=').next()?.parse().ok());
            id.is_some_and(|id: u32| id <= 143)
        })
        .map(|l| turned_half(&renumbered(l, 1000)))
        .collect();
    let bounds = if joined {
        // From one flat's vertex to the other's, clear of both between them.
        "#2001=CARTESIAN_POINT('',(0.0,0.0,0.0));\n#2002=DIRECTION('',(0.0,0.0,1.0));\n\
         #2003=DIRECTION('',(23.0,9.797958971132706,0.0));\n\
         #2004=AXIS2_PLACEMENT_3D('',#2001,#2002,#2003);\n#2005=CIRCLE('',#2004,25.0);\n\
         #2006=EDGE_CURVE('',#2,#1002,#2005,.T.);\n#2007=ORIENTED_EDGE('',*,*,#2006,.T.);\n\
         #2008=ORIENTED_EDGE('',*,*,#2006,.F.);\n#2009=ORIENTED_EDGE('',*,*,#1134,.F.);\n\
         #145=EDGE_LOOP('',(#144,#2007,#2009,#2008));"
    } else {
        "#2009=ORIENTED_EDGE('',*,*,#1134,.F.);\n#2010=EDGE_LOOP('',(#2009));\n\
         #2011=FACE_BOUND('',#2010,.T.);\n#145=EDGE_LOOP('',(#144));"
    };
    let (at, there) = (23.0 + off, -23.0 - off);
    let mut text = RING
        .replace(&line_of(RING, "145"), &format!("{half}{bounds}"))
        .replace(
            &line_of(RING, "138"),
            &format!("#138=CARTESIAN_POINT('',({at:?},0.0,0.0));"),
        )
        .replace("(#143,#152)", "(#143,#1143,#152)");
    let second = line_of(&text, "1138");
    text = text.replace(
        &second,
        &format!("#1138=CARTESIAN_POINT('',({there:?},0.0,0.0));"),
    );
    if joined {
        text
    } else {
        let face = line_of(&text, "152");
        text.replace(&face, &face.replace("(#146)", "(#146,#2011)"))
    }
}

/// The line `l` of a file with every entity number `by` higher.
fn renumbered(l: &str, by: u32) -> String {
    let mut parts = l.split('#');
    let mut out = parts.next().unwrap().to_owned();
    for part in parts {
        let end = part
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(part.len());
        let (id, rest) = part.split_at(end);
        write!(out, "#{}{rest}", by + id.parse::<u32>().unwrap()).unwrap();
    }
    out
}

/// The line `l` of a file with its point or direction turned half round the y axis.
fn turned_half(l: &str) -> String {
    let Some((head, rest)) = l.split_once("('',(") else {
        return format!("{l}\n");
    };
    if !(head.ends_with("CARTESIAN_POINT") || head.ends_with("DIRECTION")) {
        return format!("{l}\n");
    }
    let c: Vec<f64> = rest
        .trim_end_matches("));")
        .split(',')
        .map(|x| x.trim().parse().unwrap())
        .collect();
    format!("{head}('',({:?},{:?},{:?}));\n", -c[0], c[1], -c[2])
}

/// A ring with two flats says its side by itself: the other side of both would be two pieces. The
/// file may join the two by a seam or give each a bound, and its planes may stand a hair off.
#[test]
fn a_ring_with_two_flats_is_the_ring_less_both_caps() {
    let whole = 1000.0 * PI * PI;
    let mut cases = Vec::new();
    for joined in [false, true] {
        for off in [0.0, 1e-5, -1e-4] {
            cases.push((
                format!("joined {joined}, off {off:?}"),
                ring_of_two_flats(joined, off),
                2.0 * (9_738.568_039 + ring_flat() * off) - whole,
                2e-5,
            ));
        }
    }
    all_sound(cases);
}

/// A ball of radius 5 with a flat at z = 3 and one at x = -4.5, nothing joining the two rims: two
/// rims each run round the rest say the side with no face beside them, the flats listed last,
/// standing off their rims or not.
#[test]
fn a_ball_with_two_flats_and_no_seam_is_the_ball_less_both_caps() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for off in [0.0, 1e-5, 1e-4] {
            let mut p = Part::new();
            let top = p.circle(UP * 3.0, UP, ACROSS, 4.0);
            let low = (25.0_f64 - 4.5 * 4.5).sqrt();
            let side = p.circle(ACROSS * -4.5, ACROSS * -1.0, UP, low);
            let sphere = p.sphere(vec(z), vec(x), 5.0);
            let bounds = [p.bound(top, false), p.bound(side, false)];
            p.face(&bounds, sphere, true);
            for (rim, at, n, x) in [(top, 3.0, UP, ACROSS), (side, 4.5, ACROSS * -1.0, UP)] {
                let plane = p.plane(n * (at + off), n, x);
                let b = p.bound(rim, true);
                p.face(&[b], plane, true);
            }
            let flats = PI * (16.0 + low * low);
            let volume = 500.0 * PI / 3.0 - cap(5.0, 2.0) - cap(5.0, 0.5) + flats * off;
            cases.push((
                format!("axis {name}, off {off:?}"),
                p.file(1e-5),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// A ball of radius 5 cut by six planes 4.4 from its middle, each across from another and none
/// square to an axis of the file but where the sphere is turned to them: about an axis through
/// one flat the other pole lies in the flat across, and three of the spheres have no meridian
/// clear of all six rims (after the pin's `a_ball_between_flats_is_the_ball_less_their_caps`,
/// #34324).
#[test]
fn a_ball_cut_flat_like_a_die_is_the_ball_less_six_caps() {
    let volume = 500.0 * PI / 3.0 - 6.0 * cap(5.0, 0.6);
    let r = f64::sqrt(25.0 - 4.4 * 4.4);
    let flats = [[1.0, 1.0, 1.0], [1.0, -1.0, 0.0], [1.0, 1.0, -2.0]].map(|d| {
        let d = vec(d);
        d * (1.0 / d.length())
    });
    let askew = (
        "askew",
        [2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0],
        [-FRAC_1_SQRT_2, FRAC_1_SQRT_2, 0.0],
    );
    let mut cases = Vec::new();
    for (name, z, x) in AXES.into_iter().chain([askew]) {
        for marked in [false, true] {
            let mut p = Part::new();
            let mut bounds = Vec::new();
            for (i, d) in flats.into_iter().enumerate() {
                let x = flats[(i + 1) % 3];
                for n in [d, d * -1.0] {
                    let rim = p.circle(n * 4.4, n, x, r);
                    let plane = p.plane(n * 4.4, n, x);
                    let b = p.marked(rim, true, true);
                    p.face(&[b], plane, true);
                    bounds.push(p.marked(rim, false, marked && bounds.is_empty()));
                }
            }
            let sphere = p.sphere(vec(z), vec(x), 5.0);
            p.face(&bounds, sphere, true);
            cases.push((
                format!("axis {name}, marked {marked}"),
                p.file(1e-5),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// A pocket bent like a C in a ball of radius 5, from 30 to 50 degrees off z and all round it but
/// for a quarter turn, down to radius 3. The middle of its rim lies beside it, on the ball. Along
/// its sides are cones to the ball's middle, at its ends planes through it (after the pin's
/// `a_ball_round_a_c_shaped_rim_is_the_ball_less_the_pocket`, #34324).
fn ball_with_bent_pocket((z, x): (Vec3, Vec3), outer: bool) -> String {
    let off = [30.0, 50.0].map(f64::to_radians);
    let turn = [45.0, 315.0].map(f64::to_radians);
    let along = |t: f64| ACROSS * fmath::cos(t) + UP.cross(ACROSS) * fmath::sin(t);
    let at = |r: f64, p: f64, t: f64| UP * (r * fmath::cos(p)) + along(t) * (r * fmath::sin(p));
    let mut p = Part::new();
    // At the ball and at the floor: the vertices, the arcs round z and those down the ends.
    let [top, floor] = [5.0, 3.0].map(|r| {
        let v = off.map(|o| turn.map(|t| p.vertex(at(r, o, t))));
        let round = [0, 1].map(|i| {
            let o = UP * (r * fmath::cos(off[i]));
            p.arc(v[i], (o, UP, ACROSS), r * fmath::sin(off[i]))
        });
        let down = [0, 1].map(|j| {
            let z = UP.cross(along(turn[j]));
            p.arc([v[0][j], v[1][j]], (Vec3::default(), z, UP), r)
        });
        (v, round, down)
    });
    let edges = [0, 1].map(|i| {
        [0, 1].map(|j| {
            let [from, to] = [3.0, 5.0].map(|r| at(r, off[i], turn[j]));
            p.line([floor.0[i][j], top.0[i][j]], from, to)
        })
    });
    let patch = |(_, round, down): &([[u32; 2]; 2], [u32; 2], [u32; 2])| {
        [
            (down[0], true),
            (round[1], true),
            (down[1], false),
            (round[0], false),
        ]
    };
    let back = |uses: [(u32, bool); 4]| {
        let [a, b, c, d] = uses.map(|(e, forward)| (e, !forward));
        [d, c, b, a]
    };
    let sphere = p.sphere(z, x, 5.0);
    let b = p.round(&back(patch(&top)), outer);
    p.face(&[b], sphere, true);
    let sphere = p.sphere(UP, ACROSS, 3.0);
    let b = p.round(&patch(&floor), true);
    p.face(&[b], sphere, true);
    for i in [0, 1] {
        let uses = [
            (floor.1[i], true),
            (edges[i][1], true),
            (top.1[i], false),
            (edges[i][0], false),
        ];
        // The inner cone's own normal points into the pocket, the outer one's away from it.
        let out = i == 0;
        let b = p.round(&if out { uses } else { back(uses) }, true);
        let a = p.axes(UP * (3.0 * fmath::cos(off[i])), UP, ACROSS);
        let r = 3.0 * fmath::sin(off[i]);
        let cone = p.add(&format!("CONICAL_SURFACE('',#{a},{r:?},{:?})", off[i]));
        p.face(&[b], cone, out);
    }
    for j in [0, 1] {
        let uses = [
            (floor.2[j], true),
            (edges[1][j], true),
            (top.2[j], false),
            (edges[0][j], false),
        ];
        let round = UP.cross(along(turn[j]));
        let (n, uses) = if j == 0 {
            (round, back(uses))
        } else {
            (round * -1.0, uses)
        };
        let b = p.round(&uses, true);
        let plane = p.plane(Vec3::default(), n, UP);
        p.face(&[b], plane, true);
    }
    p.file(1e-5)
}

#[test]
fn a_ball_round_a_bent_pocket_is_the_ball_less_the_pocket() {
    let [near, far] = [30.0, 50.0].map(|d| fmath::cos(f64::to_radians(d)));
    let volume = 500.0 * PI / 3.0 - 1.5 * PI * (near - far) * (125.0 - 27.0) / 3.0;
    let mut cases = Vec::new();
    for (z, x) in directions() {
        for outer in [false, true] {
            cases.push((
                format!("axis {z:?}, marked {outer}"),
                ball_with_bent_pocket((z, x), outer),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// A ball standing on a round plate of radius 7: the flat beside its rim has it for a hole.
#[test]
fn a_ball_on_a_plate_is_the_ball_less_the_cap() {
    let volume = 500.0 * PI / 3.0 - cap(5.0, 1.0) + 98.0 * PI;
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for outer in [false, true] {
            let mut p = Part::new();
            let rim = p.circle(UP * 4.0, UP, ACROSS, 3.0);
            let [low, high] = [4.0, 6.0].map(|h| p.circle(UP * h, UP, ACROSS, 7.0));
            let sphere = p.sphere(vec(z), vec(x), 5.0);
            let b = p.marked(rim, false, outer);
            p.face(&[b], sphere, true);
            let plane = p.plane(UP * 4.0, UP * -1.0, ACROSS);
            let bounds = [p.marked(low, false, true), p.bound(rim, true)];
            p.face(&bounds, plane, true);
            let a = p.axes(UP * 4.0, UP, ACROSS);
            let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},7.)"));
            let bounds = [p.bound(low, true), p.bound(high, false)];
            p.face(&bounds, wall, true);
            let plane = p.plane(UP * 6.0, UP, ACROSS);
            let b = p.marked(high, true, true);
            p.face(&[b], plane, true);
            cases.push((
                format!("axis {name}, marked {outer}"),
                p.file(1e-5),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// A body of revolution about z: a ball's face of radius 5 bounded by its circle at `rim`, a
/// wall from there to the circle at `end` (height and radius) and a disc across that. The wall
/// faces away from the axis (`out`) or to it, the disc `up` or down.
fn ball_with_wall(
    (z, x): (Vec3, Vec3),
    [rim, end]: [(f64, f64); 2],
    (out, up): (bool, bool),
    same: bool,
) -> String {
    let mut p = Part::new();
    let [at_ball, at_disc] = [rim, end].map(|(h, r)| p.circle(UP * h, UP, ACROSS, r));
    // The wall runs its lower circle about z where it faces out, its upper one against it.
    let above = end.0 > rim.0;
    let first = above == out;
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(at_ball, !first, true);
    p.face(&[b], sphere, same);
    let wall = {
        // The lower circle's radius at the cone's own origin; its axis the way it widens.
        let (low, high) = if above { (rim, end) } else { (end, rim) };
        let half = fmath::atan2((high.1 - low.1).abs(), high.0 - low.0);
        let (o, z) = if high.1 < low.1 {
            (high, UP * -1.0)
        } else {
            (low, UP)
        };
        let a = p.axes(UP * o.0, z, ACROSS);
        if low.1 == high.1 {
            p.add(&format!("CYLINDRICAL_SURFACE('',#{a},{:?})", low.1))
        } else {
            p.add(&format!("CONICAL_SURFACE('',#{a},{:?},{half:?})", o.1))
        }
    };
    let bounds = [p.bound(at_ball, first), p.bound(at_disc, !first)];
    p.face(&bounds, wall, out);
    let n = if up { UP } else { UP * -1.0 };
    let disc = p.plane(UP * end.0, n, ACROSS);
    let b = p.bound(at_disc, up);
    p.face(&[b], disc, true);
    p.file(1e-5)
}

/// A frustum of height `h` between circles of radii `a` and `b`.
fn frustum(h: f64, a: f64, b: f64) -> f64 {
    PI * h * (a * a + a * b + b * b) / 3.0
}

/// A ball drilled blind, a ball on a peg, a scoop on a cone: the face beside the ball's rim is no
/// plane, and its own rims have no seam when the ball is first looked at. The cone meets the ball
/// smoothly. Whichever way the sphere's axes point it is the ball less its cap, with the hole,
/// the peg or the cone.
#[test]
fn a_ball_on_a_wall_is_the_ball_less_the_cap() {
    let ball = 500.0 * PI / 3.0;
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for (what, rims, way, volume) in [
            (
                "drilled blind",
                [(4.0, 3.0), (0.0, 3.0)],
                (false, true),
                ball - cap(5.0, 1.0) - 36.0 * PI,
            ),
            (
                "on a peg",
                [(-4.0, 3.0), (-10.0, 3.0)],
                (true, false),
                ball - cap(5.0, 1.0) + 54.0 * PI,
            ),
            (
                "on a cone",
                [(-3.0, 4.0), (-7.0, 1.0)],
                (true, false),
                ball - cap(5.0, 2.0) + frustum(4.0, 4.0, 1.0),
            ),
        ] {
            cases.push((
                format!("{what}, axis {name}"),
                ball_with_wall((vec(z), vec(x)), rims, way, true),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// Two balls of radius 5 six apart, meeting along one circle: joined, each is a ball less the cap
/// inside the other; the second scooped out of the first; and the lens in both. No plane or wall
/// is beside either rim, only another closed surface. With the axes along x or y the first two
/// came in as the lens, 108.909 mm³, closed and with no finding, or were refused.
#[test]
fn two_balls_that_meet_are_joined_scooped_or_the_lens_as_the_file_says() {
    let (ball, lens) = (500.0 * PI / 3.0, 2.0 * cap(5.0, 2.0));
    let mut cases = Vec::new();
    for (first, z, x) in AXES {
        for (second, w, u) in AXES {
            for (what, [low, high], same, volume) in [
                ("joined", [false, true], true, 2.0 * ball - lens),
                ("scooped", [false, true], false, ball - lens),
                ("the lens", [true, false], true, lens),
            ] {
                for outer in [true, false] {
                    for lower_first in [true, false] {
                        let mut p = Part::new();
                        let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
                        let lower = p.sphere(vec(z), vec(x), 5.0);
                        let axes = p.axes(UP * 6.0, vec(w), vec(u));
                        let upper = p.add(&format!("SPHERICAL_SURFACE('',#{axes},5.)"));
                        let mut faces = [
                            (p.marked(rim, low, outer), lower, true),
                            (p.marked(rim, high, outer), upper, same),
                        ];
                        if !lower_first {
                            faces.reverse();
                        }
                        for (b, surface, same) in faces {
                            p.face(&[b], surface, same);
                        }
                        cases.push((
                            format!(
                                "{what}, axes {first} and {second}, outer {outer}, lower first {lower_first}"
                            ),
                            p.file(1e-5),
                            volume,
                            millionth(volume),
                        ));
                    }
                }
            }
        }
    }
    all_sound(cases);
}

/// The lens in the two balls with the wrong sense on one of them: by that sense and its loop the
/// face is all of its ball but the cap, but inside out, so the two are no body the file may mean.
/// It stays the lens.
#[test]
fn a_lens_with_one_wrong_sense_stays_the_lens() {
    for (first, z, x) in &AXES[..2] {
        for (second, w, u) in &AXES[..2] {
            for wrong in [0, 1] {
                let mut p = Part::new();
                let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
                let lower = p.sphere(vec(*z), vec(*x), 5.0);
                let axes = p.axes(UP * 6.0, vec(*w), vec(*u));
                let upper = p.add(&format!("SPHERICAL_SURFACE('',#{axes},5.)"));
                for (i, ball) in [lower, upper].into_iter().enumerate() {
                    let b = p.marked(rim, i == 0, true);
                    p.face(&[b], ball, i != wrong);
                }
                let what = format!("axes {first} and {second}, wrong {wrong}");
                let b = try_read(&p.file(1e-5)).unwrap_or_else(|e| panic!("{what}: {e}"));
                let (v, _) = measured(&b.body);
                assert!((v - 2.0 * cap(5.0, 2.0)).abs() < 1e-6, "{what}: {v}");
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
            }
        }
    }
}

/// The faces of a cylinder of radius 10 about z between two heights.
fn drum(p: &mut Part, [low, high]: [f64; 2]) {
    let [foot, head] = [low, high].map(|h| p.circle(UP * h, UP, ACROSS, 10.0));
    let a = p.axes(Vec3::default(), UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},10.)"));
    let bounds = [p.bound(foot, true), p.bound(head, false)];
    p.face(&bounds, wall, true);
    for (rim, h, up) in [(foot, low, false), (head, high, true)] {
        let flat = p.plane(UP * h, if up { UP } else { UP * -1.0 }, ACROSS);
        let b = p.marked(rim, up, true);
        p.face(&[b], flat, true);
    }
}

/// Two balls joined, and a ball less a smaller one that comes out of it, each as a body and as
/// the void of a cylinder. There the balls' faces look the other way, written so or by their
/// shell. In the second the smaller ball's face is all of it but a cap too, and looks into it.
#[test]
fn two_balls_are_the_same_as_a_body_and_as_a_void() {
    let r = 52.0_f64.sqrt();
    let joined = 1000.0 * PI / 3.0 - 2.0 * cap(5.0, 2.0);
    let less = cap(r, r + 6.0) - cap(5.0, 8.0);
    let mut cases = Vec::new();
    for (first, z, x) in AXES {
        for (second, w, u) in AXES {
            // The first ball about the origin, met by the second along a circle of radius 4.
            for (what, rim, (middle, r), way, volume) in [
                ("joined", 3.0, (6.0, 5.0), true, joined),
                ("one less the other", -3.0, (3.0, r), false, less),
            ] {
                for void in [None, Some(true), Some(false)] {
                    // The faces as those of the body, or each turned over.
                    let body = void != Some(false);
                    let mut p = Part::new();
                    let rim = p.circle(UP * rim, UP, ACROSS, 4.0);
                    let ball = p.sphere(vec(z), vec(x), 5.0);
                    let b = p.marked(rim, !body, true);
                    p.face(&[b], ball, way == body);
                    let axes = p.axes(UP * middle, vec(w), vec(u));
                    let ball = p.add(&format!("SPHERICAL_SURFACE('',#{axes},{r:?})"));
                    let b = p.marked(rim, body, true);
                    p.face(&[b], ball, body);
                    let mut whole = volume;
                    if let Some(reversed) = void {
                        p.void(reversed);
                        drum(&mut p, [-6.0, 12.0]);
                        whole = 1800.0 * PI - volume;
                    }
                    let what = format!("{what}, axes {first} and {second}, void {void:?}");
                    cases.push((what, p.file(1e-5), whole, millionth(whole)));
                }
            }
        }
    }
    all_sound(cases);
}

/// A ball of radius 5 with a cone from its circle at z = 3 to the cone's own apex, meeting the
/// ball at an angle or smoothly. The cone's face runs up its seam and back, so its loop goes
/// through the apex.
#[test]
fn a_ball_under_a_cone_to_its_apex_is_the_ball_less_the_cap() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for apex in [7.0, 25.0 / 3.0] {
            for outer in [true, false] {
                let mut p = Part::new();
                let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
                let (from, to) = (UP * 3.0 + ACROSS * 4.0, UP * apex);
                let along = to - from;
                let length = along.length();
                let d = along * (1.0 / length);
                let start = p.point(from);
                let d = p.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d.x, d.y, d.z));
                let d = p.add(&format!("VECTOR('',#{d},1.)"));
                let line = p.add(&format!("LINE('',#{start},#{d})"));
                let tip = p.vertex(to);
                // The rim's vertex is the file's second entity.
                let seam = p.add(&format!("EDGE_CURVE('',#2,#{tip},#{line},.T.)"));
                let sphere = p.sphere(vec(z), vec(x), 5.0);
                let b = p.marked(rim, false, outer);
                p.face(&[b], sphere, true);
                let axes = p.axes(UP * 3.0, UP * -1.0, ACROSS);
                let half = fmath::atan2(4.0, apex - 3.0);
                let cone = p.add(&format!("CONICAL_SURFACE('',#{axes},4.,{half:?})"));
                let uses = [(rim, ".T."), (seam, ".T."), (seam, ".F.")]
                    .map(|(e, way)| p.add(&format!("ORIENTED_EDGE('',*,*,#{e},{way})")));
                let l = p.add(&format!(
                    "EDGE_LOOP('',(#{},#{},#{}))",
                    uses[0], uses[1], uses[2]
                ));
                let b = p.add(&format!("FACE_OUTER_BOUND('',#{l},.T.)"));
                p.face(&[b], cone, true);
                let volume = 448.0 * PI / 3.0 + 16.0 * PI * (apex - 3.0) / 3.0;
                cases.push((
                    format!("axis {name}, apex at {apex}, outer {outer}"),
                    p.file(1e-5),
                    volume,
                    millionth(volume),
                ));
            }
        }
    }
    all_sound(cases);
}

/// A ball of radius 5 cut at z = 3 by a spline surface through its circle there, the paraboloid
/// z = 3 + k (16 - x² - y²): bulging out of the cut or hollowed into it, by 128 pi k.
fn cut_by_a_spline((z, x): (Vec3, Vec3), k: f64, outer: bool) -> (String, f64) {
    let mut p = Part::new();
    let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rim, false, outer);
    p.face(&[b], sphere, true);
    let spline = p.paraboloid(3.0, 4.0, k);
    let b = p.marked(rim, true, outer);
    p.face(&[b], spline, true);
    (p.file(1e-5), 448.0 * PI / 3.0 + 128.0 * PI * k)
}

#[test]
fn a_ball_cut_by_a_spline_surface_is_the_ball_less_the_cap() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for k in [0.05, -0.05] {
            for outer in [true, false] {
                let (text, volume) = cut_by_a_spline((vec(z), vec(x)), k, outer);
                let what = format!("axis {name}, k {k}, outer {outer}");
                cases.push((what, text, volume, millionth(volume)));
            }
        }
    }
    all_sound(cases);
}

/// The seams say the side whatever the face's sense says: with the wrong one the ball is the same
/// and its face is noted as turned.
#[test]
fn a_ball_with_joined_rims_and_the_wrong_sense_is_the_same_ball() {
    for (what, text, volume) in balls() {
        let sphere = text
            .lines()
            .find(|l| l.contains("=SPHERICAL_SURFACE("))
            .and_then(|l| l.split('=').next())
            .unwrap();
        let face = text
            .lines()
            .find(|l| l.contains("=ADVANCED_FACE(") && l.contains(&format!("{sphere},")))
            .unwrap();
        let other = face.replace(",.T.);", ",.F.);");
        assert_ne!(face, other, "{what}");
        let b = try_read(&text.replace(face, &other)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let (v, _) = measured(&b.body);
        assert!((v - volume).abs() < millionth(volume), "{what}: {v}");
        assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
        let turned = |n: &Note| matches!(n, Note::TurnedFace { .. });
        assert_eq!(
            b.notes.iter().filter(|n| turned(n)).count(),
            1,
            "{what}: {:?}",
            b.notes
        );
    }
}

/// The balls of scx#417 with the bounds of the ball's face run backwards. The seams in them still
/// say which side of its rims the face is, so the body is the same, and nothing is a finding. With
/// one of two bounds run so they contradict each other, and the file is refused or read right.
#[test]
fn a_ball_with_joined_rims_whose_bounds_run_backwards_is_the_same_ball() {
    let back = |text: &str, bound: &str| {
        let turned = bound.replace(",.T.);", ",.F.);");
        assert_ne!(bound, turned);
        text.replace(bound, &turned)
    };
    for (what, text, volume) in balls() {
        let bounds = ball_bounds(text);
        let all = bounds.iter().fold(text.to_owned(), |t, b| back(&t, b));
        let b = try_read(&all).unwrap_or_else(|e| panic!("{what}: {e}"));
        let (v, _) = measured(&b.body);
        assert!((v - volume).abs() < millionth(volume), "{what}: {v}");
        assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
        if bounds.len() > 1 {
            for bound in bounds {
                if let Ok(b) = try_read(&back(text, bound)) {
                    let (v, _) = measured(&b.body);
                    assert!(
                        (v - volume).abs() < millionth(volume),
                        "{what}, {bound}: {v}"
                    );
                }
            }
        }
    }
}

/// The points the faces of `b` have as loops of their own: the surface each is on, and how far off
/// it the point's edge is recorded to stand, 0 where nothing is.
fn own_points(b: &Built) -> Vec<(&Surface, f64)> {
    let mut out = Vec::new();
    for f in b.body.faces() {
        for l in f.loops() {
            let uses: Vec<_> = l.uses().collect();
            if let [u] = uses[..]
                && matches!(u.geom(), UseGeom::Point(_))
            {
                let far = u.edge().accuracy().map_or(0.0, |r| r.acc.length().mm());
                out.push((f.surface(), far));
            }
        }
    }
    out
}

/// The one body of a file with points on a face: a solid with no finding and no note but of a
/// shell turned, its volume and area, and how many [`own_points`] it has.
fn with_points(what: &str, text: &str) -> (f64, f64, usize) {
    let b = try_read(text).unwrap_or_else(|e| panic!("{what}: {e}"));
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
    let turned = |n: &Note| matches!(n, Note::TurnedShell { .. });
    assert!(b.notes.iter().all(turned), "{what}: {:?}", b.notes);
    let (v, a) = measured(&b.body);
    (v, a, own_points(&b).len())
}

/// A ball of radius 6 bounded by points alone is the whole ball, 288 pi mm³ and 144 pi mm²,
/// whichever way its axis points and its face runs. One point is made a pole, and two bounds at one
/// vertex are one point. Points no axis holds stay on the ball, where something touches it.
#[test]
fn a_ball_bounded_by_points_alone_is_the_whole_ball() {
    let points = [
        Vec3::new(2.0, 4.0, 4.0),
        Vec3::new(-4.0, 4.0, -2.0),
        // On the meridian a seam starts from, about the first of the axes.
        Vec3::new(6.0, 0.0, 0.0),
    ];
    for (name, z, x) in AXES {
        for (at, kept) in [(&[0][..], 0), (&[0, 0], 0), (&[0, 1], 2), (&[0, 1, 2], 3)] {
            for same in [true, false] {
                let what = format!("axis {name}, points {at:?}, sense {same}");
                let mut p = Part::new();
                let sphere = p.sphere(vec(z), vec(x), 6.0);
                let vs = points.map(|q| p.vertex(q));
                let bounds: Vec<u32> = at.iter().map(|&i| p.at_vertex(vs[i])).collect();
                p.face(&bounds, sphere, same);
                let (v, a, own) = with_points(&what, &p.file(1e-5));
                assert!((v - 288.0 * PI).abs() < millionth(v), "{what}: {v}");
                assert!((a - 144.0 * PI).abs() < millionth(a), "{what}: {a}");
                // One of them at a pole of the ball's own axes is on its seam.
                let on_seam = at.contains(&2) && vec(z).cross(points[2]).length() == 0.0;
                assert_eq!(own, kept - usize::from(on_seam), "{what}");
            }
        }
    }
}

/// A ring of radii 20 and 5 with its two seams, its loop run the way that holds the ring or
/// against it, and points that bound its face too. Its face is the file's entity given.
fn whole_ring(right: bool, points: &[Vec3]) -> (String, u64) {
    let mut p = Part::new();
    let v = p.vertex(ACROSS * 25.0);
    let [round, tube] = [
        (Vec3::default(), UP, 25.0),
        (ACROSS * 20.0, Vec3::new(0.0, -1.0, 0.0), 5.0),
    ]
    .map(|(o, z, r)| {
        let a = p.axes(o, z, ACROSS);
        let c = p.add(&format!("CIRCLE('',#{a},{r:?})"));
        p.add(&format!("EDGE_CURVE('',#{v},#{v},#{c},.T.)"))
    });
    let (first, then) = if right { (round, tube) } else { (tube, round) };
    let uses = [(first, ".T."), (then, ".T."), (first, ".F."), (then, ".F.")]
        .map(|(e, way)| format!("#{}", p.add(&format!("ORIENTED_EDGE('',*,*,#{e},{way})"))));
    let l = p.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
    let mut bounds = vec![p.add(&format!("FACE_OUTER_BOUND('',#{l},.T.)"))];
    bounds.extend(points.iter().map(|&at| p.at_point(at)));
    let a = p.axes(Vec3::default(), UP, ACROSS);
    let ring = p.add(&format!("TOROIDAL_SURFACE('',#{a},20.,5.)"));
    p.face(&bounds, ring, true);
    let face = u64::from(p.faces[0]);
    (p.file(1e-5), face)
}

/// A ring, which has no pole at all, bounded by its seams and a point where something touches it:
/// the whole ring, with the point.
#[test]
fn a_ring_with_a_point_on_it_is_the_whole_ring() {
    let (text, _) = whole_ring(true, &[Vec3::new(0.0, 20.0, 5.0)]);
    let (v, a, own) = with_points("ring", &text);
    assert!((v - 1000.0 * PI * PI).abs() < millionth(v), "{v}");
    assert!((a - 400.0 * PI * PI).abs() < millionth(a), "{a}");
    assert_eq!(own, 1);
}

/// How far a point may stand off the cut ball does not hang on where the two lie: within the
/// file's allowance it is a loop of its own on the ball, and past it by more than a thousandth the
/// file waits by name. In between, far out, a last digit of the coordinates is 7.5e-9, and a point
/// written at the allowance reads as one a ten thousandth past it: it is kept there, its edge
/// recording how far off it stands (one within the resolution records nothing), and waits near the origin.
#[test]
fn a_point_off_the_cut_ball_waits_wherever_the_ball_lies() {
    for far in [0.0, 33_554_432.0] {
        for (share, on) in [(0.9999, true), (1.0001, far > 0.0), (1.002, false)] {
            let what = format!("at {far}, {share} of the allowance");
            let (gap, o): (f64, _) = (share * 1e-5, Vec3::new(far, 0.0, 0.0));
            let mut p = Part::new();
            let rim = p.circle(o + UP * 3.0, UP, ACROSS, 4.0);
            let a = p.axes(o, UP, ACROSS);
            let sphere = p.add(&format!("SPHERICAL_SURFACE('',#{a},5.)"));
            let off = Vec3::new(5.0, (gap * (10.0 + gap)).sqrt(), 0.0);
            let bounds = [p.marked(rim, false, true), p.at_point(o + off)];
            p.face(&bounds, sphere, true);
            let plane = p.plane(o + UP * 3.0, UP, ACROSS);
            let b = p.marked(rim, true, true);
            p.face(&[b], plane, true);
            let read = try_read(&p.file(1e-5));
            if on {
                let b = read.unwrap_or_else(|e| panic!("{what}: {e}"));
                let kept = own_points(&b);
                assert!(
                    matches!(kept[..], [(Surface::Sphere(_), r)] if r < gap + 5e-8 && (r >= gap - 1e-14 || share < 1.0 && r == 0.0)),
                    "{what}: {kept:?}"
                );
            } else {
                let e = read.err().unwrap_or_else(|| panic!("{what}: read"));
                assert!(e.contains("step_waits_vertex_loop"), "{what}: {e}");
            }
        }
    }
}

/// The one body `text` reads to under `opts`.
fn read_with(what: &str, text: &str, opts: &ReadOptions) -> Built {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let mut imp = run(|cx| import(&ex, opts, cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    imp.built.pop().unwrap()
}

/// Asserts `b` is the wrong side of the ball, of `volume`, with a sound check and the one note
/// that its `face` and its shell were turned over, beside that of the face.
fn found_turned(what: &str, b: &Built, face: u64, volume: f64) {
    let (v, _) = measured(&b.body);
    assert!((v - volume).abs() < 1e-3, "{what}: {v}");
    assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
    for want in [Note::TurnedFace { face }, Note::FaceAndShellTurned { face }] {
        let count = b.notes.iter().filter(|n| **n == want).count();
        assert_eq!(count, 1, "{what}, {want:?}: {:?}", b.notes);
    }
}

/// The floor of a hole: flat, or a spline surface that bulges into the hole by `k` pi / 2 mm³.
#[derive(Clone, Copy)]
enum Floor {
    Flat,
    Spline(f64),
}

/// The ball cut at z = 3 with the sense of its cut wrong, and a hole of radius 1 to z = 1 in the
/// cut where it has a `floor`, its wall and floor right. With it, the ball's face as the file's
/// entity. The cut is flat, or where `bulge` is not zero the spline z = 3 + bulge (16 - x² - y²).
fn ball_with_a_wrong_cut((z, x): (Vec3, Vec3), floor: Option<Floor>, bulge: f64) -> (String, u64) {
    let mut p = Part::new();
    let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rim, false, true);
    p.face(&[b], sphere, true);
    let ball = u64::from(p.faces[0]);
    let mut bounds = vec![p.marked(rim, true, true)];
    if let Some(floor) = floor {
        let [mouth, foot] = [3.0 + 15.0 * bulge, 1.0].map(|h| p.circle(UP * h, UP, ACROSS, 1.0));
        bounds.push(p.bound(mouth, false));
        let a = p.axes(UP, UP, ACROSS);
        let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},1.)"));
        let rims = [p.bound(mouth, true), p.bound(foot, false)];
        p.face(&rims, wall, false);
        let floor = match floor {
            Floor::Flat => p.plane(UP, UP, ACROSS),
            Floor::Spline(k) => p.paraboloid(1.0, 1.0, k),
        };
        let b = p.marked(foot, true, true);
        p.face(&[b], floor, true);
    }
    let cut = if bulge == 0.0 {
        p.plane(UP * 3.0, UP, ACROSS)
    } else {
        p.paraboloid(3.0, 4.0, bulge)
    };
    p.face(&bounds, cut, false);
    (p.file(1e-5), ball)
}

/// The volume of `ball_with_a_wrong_cut` between a spline cut and z = 3, but over the hole.
fn under_the_bulge(bulge: f64) -> f64 {
    112.5 * PI * bulge
}

/// A drilled ball whose flat is written with the wrong sense is the drilled ball: both loops of the
/// flat run against its sense, so that is what is wrong, not the rim. Where the ball's axis lay
/// along the flat it came in as the cap with a peg where the hole is. So it is with a spline
/// floor in the hole, and where the import heals.
#[test]
fn a_drilled_ball_whose_flat_has_the_wrong_sense_is_the_drilled_ball() {
    let k = 0.1;
    for (name, z, x) in AXES {
        for (floor, hole) in [(Floor::Flat, 2.0), (Floor::Spline(k), 2.0 - k / 2.0)] {
            let want = 448.0 * PI / 3.0 - hole * PI;
            let (text, _) = ball_with_a_wrong_cut((vec(z), vec(x)), Some(floor), 0.0);
            for opts in [ReadOptions::default(), ReadOptions::default().healing()] {
                let b = read_with(name, &text, &opts);
                let (v, _) = measured(&b.body);
                assert!((v - want).abs() < millionth(want), "axis {name}: {v}");
                assert!(b.findings.list.is_empty(), "{name}: {:?}", b.findings.list);
                let said = |n: &Note| matches!(n, Note::FaceAndShellTurned { .. });
                assert!(!b.notes.iter().any(said), "axis {name}: {:?}", b.notes);
            }
        }
    }
}

/// A drilled ball cut by a spline written with the wrong sense: the cut contradicts itself, so the
/// ball's side is not settled, and it comes in as the cap with a peg where the hole is, closed.
/// The ball's face and the shell were both turned over for it, and a note says so beside the
/// two of the turns, also where the import heals.
#[test]
fn a_ball_whose_cut_contradicts_itself_is_noted() {
    for (name, z, x) in [AXES[0], AXES[1]] {
        let (text, ball) = ball_with_a_wrong_cut((vec(z), vec(x)), Some(Floor::Flat), 0.01);
        for (how, opts) in [
            ("read", ReadOptions::default()),
            ("read and healed", ReadOptions::default().healing()),
        ] {
            let what = format!("axis {name}, {how}");
            let b = read_with(&what, &text, &opts);
            let volume = cap(5.0, 2.0) + 2.0 * PI - under_the_bulge(0.01);
            found_turned(&what, &b, ball, volume);
        }
    }
}

/// The same with a spline floor in the hole, read with the gaps of its edges sampled. A body with
/// a spline is built again with them proved where its check finds a fault, but which side the
/// ball's face is does not hang on them, and the note asks for no second build. So the read
/// finishes on what one proved build takes. It was refused, out of budget, with the first build
/// done.
#[test]
fn a_ball_turned_with_its_shell_is_not_built_again_for_its_spline_floor() {
    let k = 0.1;
    for (name, z, x) in [AXES[0], AXES[1]] {
        let (text, ball) = ball_with_a_wrong_cut((vec(z), vec(x)), Some(Floor::Spline(k)), 0.01);
        let ex = scx_p21::parse(&text).unwrap().exchange;
        let read = |settings: Settings| {
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::default());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut imp = import(&ex, &ReadOptions::default(), cx).unwrap();
            let why = imp.unbuilt.pop().map(|u| u.why);
            let built = imp.built.pop().ok_or(why);
            (built, scratch.charged())
        };
        let (proved, whole) = read(Settings::new());
        let volume = cap(5.0, 2.0) + (2.0 - k / 2.0) * PI - under_the_bulge(0.01);
        found_turned(name, &proved.unwrap(), ball, volume);
        for proofs in [Proofs::Defer, Proofs::Sample] {
            let what = format!("axis {name}, {proofs:?}");
            let (b, charged) = read(Settings::new().with_proofs(proofs).with_budget(whole));
            let b = b.unwrap_or_else(|why| panic!("{what}: {why:?}, {charged} of {whole}"));
            found_turned(&what, &b, ball, volume);
        }
    }
}

/// A rod with domed ends, their balls' axes across it, with all its loops run the wrong way
/// round: every face was turned over, the wall too, which its loops bound one way only, and then
/// the shell. So each face has the sense the file gives it after all, and the notes stay notes.
#[test]
fn a_domed_rod_whose_loops_all_run_the_wrong_way_round_has_the_two_notes_alone() {
    let mut p = Part::new();
    let ends = [0.0, 4.0].map(|h| p.vertex(UP * h + ACROSS * 2.0));
    let [low, high] = [0, 1].map(|i| p.arc([ends[i]; 2], (UP * [0.0, 4.0][i], UP, ACROSS), 2.0));
    let seam = p.line(ends, ACROSS * 2.0, ACROSS * 2.0 + UP * 4.0);
    let a = p.axes(Vec3::default(), UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},2.)"));
    // Right would be the lower rim out, the seam up, the upper rim back, the seam down.
    let b = p.round(
        &[(seam, true), (high, true), (seam, false), (low, false)],
        true,
    );
    p.face(&[b], wall, true);
    // Balls of radius 2.5 through the rims, their centres in the rod.
    for (rim, h, forward) in [(low, 1.5, true), (high, 2.5, false)] {
        let a = p.axes(UP * h, ACROSS, UP);
        let ball = p.add(&format!("SPHERICAL_SURFACE('',#{a},2.5)"));
        let b = p.marked(rim, forward, true);
        p.face(&[b], ball, true);
    }
    let b = read_with("rod", &p.file(1e-5), &ReadOptions::default());
    let (v, _) = measured(&b.body);
    let volume = 16.0 * PI + 2.0 * cap(2.5, 1.0);
    assert!((v - volume).abs() < millionth(v), "{v}");
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    let count = |k: fn(&Note) -> bool| b.notes.iter().filter(|n| k(n)).count();
    assert_eq!(
        [
            count(|n| matches!(n, Note::TurnedFace { .. })),
            count(|n| matches!(n, Note::TurnedShell { .. })),
        ],
        [3, 1],
        "{:?}",
        b.notes
    );
}

/// The ball cut flat at z = 3 with a circle of its own for each face, the flat's `off` higher, and
/// the ball's face as the file's entity.
fn ball_in_two((z, x): (Vec3, Vec3), off: f64) -> (String, u64) {
    let mut p = Part::new();
    let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rim, false, true);
    p.face(&[b], sphere, true);
    let ball = u64::from(p.faces[0]);
    let at = UP * (3.0 + off);
    let rim = p.circle(at, UP, ACROSS, 4.0);
    let plane = p.plane(at, UP, ACROSS);
    let b = p.marked(rim, true, true);
    p.face(&[b], plane, true);
    (p.file(1e-3), ball)
}

/// The ball cut flat with a circle of its own for each face, which only a read that closes gaps
/// joins. Its faces are built one by one, with none beside them to settle the side, and the
/// stitch turns what it sews without a note. Along x and y that is the cap, and is noted; along
/// z the ball stands as written.
#[test]
fn a_ball_sewn_on_the_wrong_side_is_noted() {
    for (name, z, x) in AXES {
        for off in [0.0, 1e-5] {
            let what = format!("axis {name}, off {off:?}");
            let (text, ball) = ball_in_two((vec(z), vec(x)), off);
            let b = read_with(&what, &text, &ReadOptions::default().closing_gaps());
            assert!(b.stitch.is_some(), "{what}");
            if name == "z" {
                let (v, _) = measured(&b.body);
                assert!((v - 448.0 * PI / 3.0).abs() < 1e-3, "{what}: {v}");
                assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings.list);
            } else {
                found_turned(&what, &b, ball, cap(5.0, 2.0));
            }
        }
    }
}

/// A quarter turn of a rod of radius 1 bent round 5, its round face written with its own seam and
/// its loop run the wrong way round, its two flat ends right. The face is where its seam is, so
/// it is the rod, with the two notes and no finding (after the pin's
/// `a_bent_rod_whose_torus_faces_are_all_turned_is_the_rod`, #34575).
#[test]
fn a_bent_rod_run_the_wrong_way_round_has_the_two_notes_alone() {
    let side = UP.cross(ACROSS);
    let mut p = Part::new();
    let ends = [ACROSS, side].map(|d| p.vertex(d * 6.0));
    let along = [side, ACROSS * -1.0];
    let [first, last] = [0, 1].map(|i| {
        let d = [ACROSS, side][i];
        p.arc([ends[i]; 2], (d * 5.0, along[i], d), 1.0)
    });
    let seam = p.arc(ends, (Vec3::default(), UP, ACROSS), 6.0);
    // Right would be the seam out, the last section back, the seam back, the first section out.
    let b = p.round(
        &[(first, false), (seam, true), (last, true), (seam, false)],
        true,
    );
    let a = p.axes(Vec3::default(), UP, ACROSS);
    let ring = p.add(&format!("TOROIDAL_SURFACE('',#{a},5.,1.)"));
    p.face(&[b], ring, true);
    let round = u64::from(p.faces[0]);
    for (section, way, d, forward) in [
        (first, along[0] * -1.0, ACROSS, false),
        (last, along[1], side, true),
    ] {
        let plane = p.plane(d * 5.0, way, d);
        let b = p.marked(section, forward, true);
        p.face(&[b], plane, true);
    }
    let b = read_with("rod", &p.file(1e-5), &ReadOptions::default());
    let (v, _) = measured(&b.body);
    assert!((v - 2.5 * PI * PI).abs() < millionth(v), "{v}");
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        matches!(b.notes[..], [Note::TurnedFace { face: f }, Note::TurnedShell { .. }] if f == round),
        "{:?}",
        b.notes
    );
}

/// A whole ring bounded by its own two seams, its loop run the wrong way round: the face and its
/// shell are turned over, but it has no rim and so no other side to be on. It is the ring of
/// radii 20 and 5 with the two notes, and no finding.
#[test]
fn a_whole_ring_run_the_wrong_way_round_has_the_two_notes_alone() {
    let (text, face) = whole_ring(false, &[]);
    let b = read_with("ring", &text, &ReadOptions::default());
    let (v, _) = measured(&b.body);
    assert!((v - 1000.0 * PI * PI).abs() < millionth(v), "{v}");
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    assert!(
        matches!(b.notes[..], [Note::TurnedFace { face: f }, Note::TurnedShell { .. }] if f == face),
        "{:?}",
        b.notes
    );
}

/// A ball of radius 5 cut flat at z = 3, its rim one whole circle, with an edge of the face that
/// runs on `down` radians from the rim and back.
fn cut_ball_with_edge((z, x): (Vec3, Vec3), down: f64) -> String {
    let mut p = Part::new();
    let from = fmath::atan2(4.0, 3.0);
    let at = |t: f64| UP * (5.0 * fmath::cos(t)) + ACROSS * (5.0 * fmath::sin(t));
    let start = p.vertex(at(from));
    let a = p.axes(UP * 3.0, UP, ACROSS);
    let c = p.add(&format!("CIRCLE('',#{a},4.)"));
    let rim = p.between([start, start], c);
    let end = p.vertex(at(from + down));
    let edge = p.arc([start, end], (Vec3::default(), UP.cross(ACROSS), UP), 5.0);
    let sphere = p.sphere(z, x, 5.0);
    let b = p.round(&[(rim, false), (edge, true), (edge, false)], true);
    p.face(&[b], sphere, true);
    let plane = p.plane(UP * 3.0, UP, ACROSS);
    let b = p.marked(rim, true, true);
    p.face(&[b], plane, true);
    p.file(1e-5)
}

/// One rim, and an edge that runs from it into the face and ends there: the face is the side of
/// the rim the edge is on.
#[test]
fn a_ball_with_an_edge_that_ends_in_its_face_is_the_ball_less_the_cap() {
    let volume = 448.0 * PI / 3.0;
    let mut cases = Vec::new();
    let axes = AXES.map(|(_, z, x)| (vec(z), vec(x)));
    for (i, axes) in axes.into_iter().chain(directions()).enumerate() {
        for down in [0.2, 1.0, 1.8] {
            cases.push((
                format!("axes {i} along {:?}, {down} long", axes.0),
                cut_ball_with_edge(axes, down),
                volume,
                millionth(volume),
            ));
        }
    }
    all_sound(cases);
}

/// The ring cut flat with an edge that runs from its rim round the ring and ends there: off the
/// piece the flat cuts away, it says that the face is the rest.
#[test]
fn a_ring_with_an_edge_that_ends_in_its_face_is_the_ring_less_the_cap() {
    let mut cases = Vec::new();
    for turn in [0.5_f64, 2.0, 4.0] {
        // From the vertex at (23, 9.798, 0) about the ring's axis, at radius 25.
        let (sin, cos) = fmath::sin_cos(fmath::atan2(9.797_958_971_132_706, 23.0) + turn);
        let (x, y) = (25.0 * cos, 25.0 * sin);
        let bounds = format!(
            "#2001=CARTESIAN_POINT('',(0.0,0.0,0.0));\n#2002=DIRECTION('',(0.0,0.0,1.0));\n\
             #2003=DIRECTION('',(23.0,9.797958971132706,0.0));\n\
             #2004=AXIS2_PLACEMENT_3D('',#2001,#2002,#2003);\n#2005=CIRCLE('',#2004,25.0);\n\
             #2006=CARTESIAN_POINT('',({x:?},{y:?},0.0));\n#2007=VERTEX_POINT('',#2006);\n\
             #2008=EDGE_CURVE('',#2,#2007,#2005,.T.);\n#2009=ORIENTED_EDGE('',*,*,#2008,.T.);\n\
             #2010=ORIENTED_EDGE('',*,*,#2008,.F.);\n#145=EDGE_LOOP('',(#144,#2009,#2010));"
        );
        cases.push((
            format!("{turn} round"),
            RING.replace(&line_of(RING, "145"), &bounds),
            9_738.568_039,
            millionth(9_738.568_039),
        ));
    }
    all_sound(cases);
}

/// A ball of radius 5 cut flat at z = -1, with two small flats, one at the top and one low on its
/// side. The cut's rim and the top's are joined by two edges: from the cut's one vertex, below the
/// small flat, a sixth of a turn round the ball, and up from there. Seen from the second edge the
/// small flat hides that vertex, so the seam to the cut's rim must meet it elsewhere.
fn ball_with_a_hidden_vertex((z, x): (Vec3, Vec3)) -> (String, f64) {
    let at = |lat: f64, turn: f64| {
        let (up, out) = fmath::sin_cos(lat.to_radians());
        let (sin, cos) = fmath::sin_cos(turn.to_radians());
        UP * up + (ACROSS * cos + UP.cross(ACROSS) * sin) * out
    };
    let mut p = Part::new();
    // Each flat about its direction, that far from the centre, its rim from its point along x.
    let mut rim = |d: Vec3, h: f64, x: Vec3| {
        let r = (25.0 - h * h).sqrt();
        let v = p.vertex(d * h + x * r);
        let a = p.axes(d * h, d, x);
        let c = p.add(&format!("CIRCLE('',#{a},{r:?})"));
        let e = p.between([v, v], c);
        let plane = p.plane(d * h, d, x);
        let b = p.marked(e, true, true);
        p.face(&[b], plane, true);
        (v, e)
    };
    let (cut, side) = (UP * -1.0, at(18.0, 24.0));
    let low = 5.0 * fmath::cos(6_f64.to_radians());
    let (v, first) = rim(cut, 1.0, ACROSS);
    let (w, top) = rim(UP, 4.9, at(0.0, 60.0));
    let (_, small) = rim(side, low, at(-72.0, 24.0));
    let [from, knee] = [ACROSS * (24_f64.sqrt() / 5.0) - UP * 0.2, at(-5.0, 60.0)];
    let q = p.vertex(knee * 5.0);
    let n = from.cross(knee);
    let round = p.arc([v, q], (Vec3::default(), n * (1.0 / n.length()), from), 5.0);
    let up = knee.cross(UP);
    let up = p.arc(
        [q, w],
        (Vec3::default(), up * (1.0 / up.length()), knee),
        5.0,
    );
    let sphere = p.sphere(z, x, 5.0);
    let joined = [
        (first, false),
        (round, true),
        (up, true),
        (top, false),
        (up, false),
        (round, false),
    ];
    let bounds = [p.round(&joined, true), p.bound(small, false)];
    p.face(&bounds, sphere, true);
    let volume = 500.0 * PI / 3.0 - cap(5.0, 4.0) - cap(5.0, 5.0 - 4.9) - cap(5.0, 5.0 - low);
    (p.file(1e-5), volume)
}

/// The rim the new seam meets away from any vertex is split there, and the face goes on with its
/// two parts, not with the edge that is no more.
#[test]
fn a_ball_whose_seam_splits_a_rim_is_the_ball_less_its_caps() {
    let axes = AXES.map(|(_, z, x)| (vec(z), vec(x)));
    all_sound(axes.into_iter().chain(directions()).map(|axes| {
        let (text, volume) = ball_with_a_hidden_vertex(axes);
        (
            format!("axis {:?}", axes.0),
            text,
            volume,
            millionth(volume),
        )
    }));
}

/// A solid's knife edge is no fold. A cylinder of radius 7 with a hollow ball of radius 5 in it
/// that opens at a rim 0.03 mm wide in its top, and a post a hair thinner than the ball that is
/// hollowed out from below: along the rim the ball's inside and the flat, or the wall, look
/// opposite ways to 0.4 degrees, on the same side of it, and both are right.
#[test]
fn a_hollow_with_a_knife_edge_keeps_its_side() {
    let near = 4.9999_f64;
    let tiny = (25.0 - near * near).sqrt();
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for outer in [true, false] {
            let mut p = Part::new();
            let rim = p.circle(UP * near, UP, ACROSS, tiny);
            let [low, high] = [-6.0, near].map(|h| p.circle(UP * h, UP, ACROSS, 7.0));
            let sphere = p.sphere(vec(z), vec(x), 5.0);
            let b = p.marked(rim, true, outer);
            p.face(&[b], sphere, false);
            let top = p.plane(UP * near, UP, ACROSS);
            let bounds = [p.marked(high, true, true), p.bound(rim, false)];
            p.face(&bounds, top, true);
            let a = p.axes(Vec3::default(), UP, ACROSS);
            let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},7.)"));
            let bounds = [p.bound(low, true), p.bound(high, false)];
            p.face(&bounds, wall, true);
            let floor = p.plane(UP * -6.0, UP * -1.0, ACROSS);
            let b = p.marked(low, false, true);
            p.face(&[b], floor, true);
            let ball = 500.0 * PI / 3.0 - cap(5.0, 5.0 - near);
            let volume = 49.0 * PI * (near + 6.0) - ball;
            let what = format!("a hollow, axis {name}, outer {outer}");
            cases.push((what, p.file(1e-5), volume, millionth(volume)));

            let mut p = Part::new();
            let [rim, high] = [tiny, 8.0].map(|h| p.circle(UP * h, UP, ACROSS, near));
            let sphere = p.sphere(vec(z), vec(x), 5.0);
            let b = p.marked(rim, false, outer);
            p.face(&[b], sphere, false);
            let a = p.axes(Vec3::default(), UP, ACROSS);
            let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},{near:?})"));
            let bounds = [p.bound(rim, true), p.bound(high, false)];
            p.face(&bounds, wall, true);
            let top = p.plane(UP * 8.0, UP, ACROSS);
            let b = p.marked(high, true, true);
            p.face(&[b], top, true);
            let volume = near * near * PI * (8.0 - tiny) - cap(5.0, 5.0 - tiny);
            let what = format!("a post, axis {name}, outer {outer}");
            cases.push((what, p.file(1e-5), volume, millionth(volume)));
        }
    }
    all_sound(cases);
}

/// A body of revolution about z by its profile, points at a height and a radius, from the axis to
/// the axis with the material on its left. The part from point `ball` to the next lies on the
/// ball of radius 5 about the origin and ends on the axis, with a `slit` across it there, an arc run
/// out and back; every other is flat or on a cylinder or a cone. With the body's volume.
fn revolved(
    (z, x): (Vec3, Vec3),
    profile: &[(f64, f64)],
    ball: usize,
    slit: bool,
) -> (String, f64) {
    let mut p = Part::new();
    let rims: Vec<Option<u32>> = profile
        .iter()
        .map(|&(h, r)| (r > 0.0).then(|| p.circle(UP * h, UP, ACROSS, r)))
        .collect();
    let mut volume = 0.0;
    for (i, w) in profile.windows(2).enumerate() {
        let (from, to) = (w[0], w[1]);
        let up = to.0 > from.0;
        let mut bounds: Vec<u32> = [(rims[i], true), (rims[i + 1], false)]
            .into_iter()
            .filter_map(|(rim, forward)| Some((rim?, forward)))
            .enumerate()
            .map(|(k, (rim, forward))| p.marked(rim, forward, k == 0))
            .collect();
        if i == ball {
            if slit {
                let end = if from.1 == 0.0 { from.0 } else { to.0 };
                let down = UP * end.signum();
                let ends = [-0.1, 0.1_f64].map(|t| {
                    let (sin, cos) = fmath::sin_cos(t);
                    p.vertex((ACROSS * sin + down * cos) * 5.0)
                });
                let arc = p.arc(ends, (Vec3::default(), down.cross(ACROSS), down), 5.0);
                bounds.push(p.round(&[(arc, true), (arc, false)], false));
            }
            let s = p.sphere(z, x, 5.0);
            p.face(&bounds, s, up);
            let part = |h: f64| PI * (25.0 * h - h * h * h / 3.0);
            volume += part(to.0) - part(from.0);
        } else if from.0 == to.0 {
            let out = if to.1 > from.1 { UP * -1.0 } else { UP };
            let s = p.plane(UP * from.0, out, ACROSS);
            p.face(&bounds, s, true);
        } else {
            let (low, high) = if up { (from, to) } else { (to, from) };
            let half = fmath::atan2((high.1 - low.1).abs(), high.0 - low.0);
            // The narrow end's circle at the cone's own origin, its axis the way it widens.
            let (o, way) = if high.1 < low.1 {
                (high, UP * -1.0)
            } else {
                (low, UP)
            };
            let a = p.axes(UP * o.0, way, ACROSS);
            let s = if low.1 == high.1 {
                p.add(&format!("CYLINDRICAL_SURFACE('',#{a},{:?})", o.1))
            } else {
                p.add(&format!("CONICAL_SURFACE('',#{a},{:?},{half:?})", o.1))
            };
            p.face(&bounds, s, up);
            let wall = frustum(high.0 - low.0, low.1, high.1);
            volume += if up { wall } else { -wall };
        }
    }
    (p.file(1e-5), volume)
}

/// A ball exactly tangent to the wall beside it that looks the other way there: a post hollowed
/// out by a half ball of its own radius, a cone with a ball in it that opens where the two touch,
/// a dome that fills a bore's floor. Its edge or its slot has no angle, and is right all the same.
/// The post came in with the outer half ball on it, 890.118 mm³ for 366.519.
#[test]
fn a_ball_tangent_to_the_wall_it_looks_away_from_keeps_its_side() {
    let mut cases = Vec::new();
    for (name, z, x) in AXES {
        for (what, profile, ball) in [
            (
                "post",
                &[(5.0, 0.0), (0.0, 5.0), (8.0, 5.0), (8.0, 0.0)][..],
                0,
            ),
            (
                "cone",
                &[(-6.0, 0.0), (-6.0, 10.75), (3.0, 4.0), (-5.0, 0.0)],
                2,
            ),
            (
                "bore",
                &[
                    (-5.0, 0.0),
                    (-5.0, 8.0),
                    (6.0, 8.0),
                    (6.0, 5.0),
                    (0.0, 5.0),
                    (5.0, 0.0),
                ],
                4,
            ),
        ] {
            for slit in [false, true] {
                let (text, volume) = revolved((vec(z), vec(x)), profile, ball, slit);
                let what = format!("{what}, axis {name}, slit {slit}");
                cases.push((what, text, volume, millionth(volume)));
            }
        }
    }
    let post = 200.0 * PI - 250.0 * PI / 3.0;
    assert!((cases[0].2 - post).abs() < 1e-9, "{}", cases[0].2);
    all_sound(cases);
}

/// `text` with every face on a surface of a `kind` turned over: its `sense`, the way round of its
/// `bounds`, or both.
fn turned_over(text: &str, kind: &str, (sense, bounds): (bool, bool)) -> String {
    let flip = |l: &str| {
        let (head, way) = l.rsplit_once(',').unwrap();
        let way = if way == ".T.);" { ".F.);" } else { ".T.);" };
        format!("{head},{way}")
    };
    let mut out: Vec<String> = text.lines().map(str::to_owned).collect();
    for l in text.lines().filter(|l| l.contains("=ADVANCED_FACE(")) {
        let (list, rest) = l.split_once("',(").unwrap().1.split_once("),#").unwrap();
        if !line_of(text, rest.split(',').next().unwrap()).contains(kind) {
            continue;
        }
        let turned = list.split(',').map(|b| line_of(text, &b[1..]));
        let turned: Vec<String> = turned.filter(|_| bounds).collect();
        for m in &mut out {
            if turned.contains(m) || (sense && m == l) {
                *m = flip(m);
            }
        }
    }
    out.join("\n") + "\n"
}

/// A tip whose ball has the wrong sense and an edge run out and back in it. A cone with a ball in
/// it that opens where the two touch is written so, and the reader takes it for one, with the
/// slit as without. It turned the face to and fro for ever, and the process was aborted.
#[test]
fn a_slit_in_a_tip_with_the_wrong_sense_comes_to_an_end() {
    for (name, z, x) in AXES {
        let [with, without] = [true, false].map(|slit| {
            let profile = [(-6.0, 0.0), (-6.0, 10.75), (3.0, 4.0), (5.0, 0.0)];
            let (text, tip) = revolved((vec(z), vec(x)), &profile, 2, slit);
            let text = turned_over(&text, "SPHERICAL_SURFACE", (true, false));
            let b = try_read(&text).unwrap_or_else(|e| panic!("axis {name}, slit {slit}: {e}"));
            (measured(&b.body).0, tip - 500.0 * PI / 3.0)
        });
        for (v, hollow) in [with, without] {
            assert!((v - hollow).abs() < millionth(v), "axis {name}: {v}");
        }
    }
}

/// A face turned over as a whole, its sense and its loops, is right in itself and runs its rim the
/// way the ball does. A flat a hair off the rim, a spline and a bulging wall say that something is
/// wrong there, not which of the two faces.
///
/// Where the two are all of the body nothing else says it, and the file is refused by name. On a
/// post the foot does: with the wall turned over the ball stays, and the ball turned over is, by
/// its sense, a dimple in the post with its rim run backwards, as on a post with a cylinder's wall.
#[test]
fn of_a_ball_and_the_face_beside_it_the_rest_of_the_body_says_which_is_turned_over() {
    let dimpled = on_a_barrel() - 500.0 * PI / 3.0;
    let mut faults = Vec::new();
    for (name, z, x) in AXES {
        let axes = (vec(z), vec(x));
        let (spline, _) = cut_by_a_spline(axes, 0.05, true);
        let post = |kind| ball_on_a_barrel(axes, kind, [true, false], false, true);
        for (what, text, beside, on_post) in [
            (
                "a flat a hair off",
                cut_ball(axes, 1e-4, 1e-5, true),
                "PLANE(",
                false,
            ),
            ("a spline", spline, "B_SPLINE_SURFACE_WITH_KNOTS(", false),
            (
                "a bulging spline",
                post(Barrel::Spline),
                "RATIONAL_B_SPLINE_SURFACE(",
                true,
            ),
            (
                "a bulging spline, swapped",
                post(Barrel::Swapped),
                "RATIONAL_B_SPLINE_SURFACE(",
                true,
            ),
            (
                "a turned profile",
                post(Barrel::Turned),
                "SURFACE_OF_REVOLUTION(",
                true,
            ),
        ] {
            for kind in ["SPHERICAL_SURFACE(", beside] {
                let turned = turned_over(&text, kind, (true, true));
                assert_ne!(turned, text);
                let want = match (on_post, kind == beside) {
                    (false, _) => None,
                    (true, true) => Some(on_a_barrel()),
                    (true, false) => Some(dimpled),
                };
                let got = try_read(&turned).map(|b| measured(&b.body).0);
                let held = match (&got, want) {
                    (Ok(v), Some(want)) => (v - want).abs() < millionth(want),
                    (Err(e), None) => e.contains("step_waits_seamless"),
                    _ => false,
                };
                if !held {
                    faults.push(format!(
                        "axis {name}, {what}, {kind}: {got:?}, {want:?} expected"
                    ));
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// A domed post: a ball of radius near 8 on the rounded edge of a post, a ring of radii 3 and 2,
/// the ball's sense wrong. Where the two are tangent within what each may be off, the ball says
/// nothing by itself and is the dome. An edge a hair off turns the ring's normal by more than the
/// larger ball's, so both radii count: here the normals are 0.004 apart, over twice the
/// allowance by the ball's radius.
#[test]
fn a_dome_nearly_tangent_to_a_small_round_is_the_dome() {
    let at = 3.0_f64.sqrt();
    // About its own axis a cap is taken by its sense, as before.
    for (name, z, x) in [AXES[0], AXES[1]] {
        // The rim of radius 4 lies on the ball, whose normal leans 0.004 further out there.
        let r = 4.0 / fmath::sin(PI / 6.0 + 0.004);
        let middle = at - (r * r - 16.0).sqrt();
        let mut p = Part::new();
        let [foot, belt] = [-6.0, 0.0].map(|h| p.circle(UP * h, UP, ACROSS, 5.0));
        let rim = p.circle(UP * at, UP, ACROSS, 4.0);
        let a = p.axes(UP * middle, vec(z), vec(x));
        let ball = p.add(&format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
        let b = p.marked(rim, true, true);
        p.face(&[b], ball, false);
        let a = p.axes(Vec3::default(), UP, ACROSS);
        let ring = p.add(&format!("TOROIDAL_SURFACE('',#{a},3.,2.)"));
        let bounds = [p.bound(belt, true), p.bound(rim, false)];
        p.face(&bounds, ring, true);
        let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},5.)"));
        let bounds = [p.bound(foot, true), p.bound(belt, false)];
        p.face(&bounds, wall, true);
        let floor = p.plane(UP * -6.0, UP * -1.0, ACROSS);
        let b = p.marked(foot, false, true);
        p.face(&[b], floor, true);
        let round = PI * (15.0 * at + 4.0 * PI);
        let volume = 150.0 * PI + round + cap(r, middle + r - at);
        let b = try_read(&p.file(1e-2)).unwrap_or_else(|e| panic!("axis {name}: {e}"));
        let (v, _) = measured(&b.body);
        assert!((v - volume).abs() < millionth(v), "axis {name}: {v}");
    }
}

/// How the wall of a bulging post is written.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Barrel {
    /// A rational spline, its normal out.
    Spline,
    /// The same with its parameters exchanged, its normal in.
    Swapped,
    /// Its profile turned about the axis.
    Turned,
}

/// A ball of radius 5 on a bulging post 7 high, between circles of radius 3. The post's wall is
/// bounded by its two rims, each run about +z where `runs` says so, or by one loop with a `seam`.
fn ball_on_a_barrel(
    (z, x): (Vec3, Vec3),
    kind: Barrel,
    runs: [bool; 2],
    seam: bool,
    outer: bool,
) -> String {
    let profile = [(3.0, -11.0), (4.0, -7.5), (3.0, -4.0)];
    let mut p = Part::new();
    let ends = [profile[0], profile[2]].map(|(r, h)| (p.vertex(ACROSS * r + UP * h), h));
    let [low, high] = ends.map(|(v, h)| p.arc([v, v], (UP * h, UP, ACROSS), 3.0));
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(high, true, outer);
    p.face(&[b], sphere, true);
    let line = |p: &mut Part| {
        let points = profile.map(|(r, h)| format!("#{}", p.point(ACROSS * r + UP * h)));
        p.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            points.join(",")
        ))
    };
    let wall = if kind == Barrel::Turned {
        let line = line(&mut p);
        let o = p.point(Vec3::default());
        let up = p.add("DIRECTION('',(0.,0.,1.))");
        let axis = p.add(&format!("AXIS1_PLACEMENT('',#{o},#{up})"));
        p.add(&format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"))
    } else {
        let around = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let mut rows: Vec<Vec<(Vec3, f64)>> = (0..)
            .zip(around)
            .map(|(i, (c, s))| {
                let w = if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
                let at = |r: f64, h: f64| (ACROSS * c + UP.cross(ACROSS) * s) * r + UP * h;
                profile.map(|(r, h)| (at(r, h), w)).to_vec()
            })
            .collect();
        let round = ("(3,2,2,2,3)", "(0.,1.,2.,3.,4.)");
        let mut dirs = [round, ("(3,3)", "(0.,1.)")];
        if kind == Barrel::Swapped {
            rows = (0..3)
                .map(|j| rows.iter().map(|r| r[j]).collect())
                .collect();
            dirs.reverse();
        }
        p.net(&rows, dirs)
    };
    let bounds = if seam {
        let line = line(&mut p);
        let up = p.between([ends[0].0, ends[1].0], line);
        vec![p.round(
            &[(low, runs[0]), (up, true), (high, runs[1]), (up, false)],
            true,
        )]
    } else {
        vec![p.bound(low, runs[0]), p.bound(high, runs[1])]
    };
    p.face(&bounds, wall, kind != Barrel::Swapped);
    let foot = p.plane(UP * -11.0, UP * -1.0, ACROSS);
    let b = p.marked(low, false, true);
    p.face(&[b], foot, true);
    p.file(1e-5)
}

/// The ball on the post and the post: its radius is 3 + 2 t (1 - t) at the height 7 t.
fn on_a_barrel() -> f64 {
    500.0 * PI / 3.0 - cap(5.0, 1.0) + 7.0 * PI * (9.0 + 2.0 + 2.0 / 15.0)
}

/// A wall on a spline, or on a profile turned about an axis, that closes round one way says the
/// side of the ball on it as a cylinder's does. Written right, the ball came in as the cap inside
/// the post, 230.17 mm³ for 753.77, closed and with no finding.
#[test]
fn a_ball_on_a_bulging_post_is_the_ball_and_the_post() {
    let axes = AXES.map(|(_, z, x)| (vec(z), vec(x)));
    let mut cases = Vec::new();
    for axes in axes.into_iter().chain(directions()) {
        for kind in [Barrel::Spline, Barrel::Swapped, Barrel::Turned] {
            for (seam, outer) in [(false, true), (false, false), (true, true)] {
                cases.push((
                    format!("axis {:?}, {kind:?}, seam {seam}, outer {outer}", axes.0),
                    ball_on_a_barrel(axes, kind, [true, false], seam, outer),
                    on_a_barrel(),
                    millionth(on_a_barrel()),
                ));
            }
        }
    }
    all_sound(cases);
}

/// The same post with both rims of its wall wound one way: the body is refused, or it is the
/// ball and the post, never the wrong side of the ball.
#[test]
fn a_ball_on_a_bulging_post_with_a_rim_backwards_is_never_the_wrong_side() {
    for (name, z, x) in AXES {
        for kind in [Barrel::Spline, Barrel::Swapped, Barrel::Turned] {
            for runs in [true, false] {
                let what = format!("axis {name}, {kind:?}, both about +z {runs}");
                let text = ball_on_a_barrel((vec(z), vec(x)), kind, [runs; 2], false, true);
                match try_read(&text) {
                    Ok(b) => {
                        let (v, _) = measured(&b.body);
                        let off = (v - on_a_barrel()).abs();
                        assert!(off < millionth(v), "{what}: {v}, {:?}", b.notes);
                    }
                    Err(e) => assert!(e.contains("step_waits_seamless"), "{what}: {e}"),
                }
            }
        }
    }
}

/// Each body of scx#417 written and read back is the same body.
#[test]
fn the_balls_and_the_ring_are_written_and_read_back() {
    let (off, unc) = (1e-5, 1e-5);
    let mut files: Vec<(String, String, f64)> = balls()
        .map(|(what, text, volume)| (what.to_owned(), text.to_owned(), volume))
        .into();
    files.push(("two holes".to_owned(), TWO_HOLES.to_owned(), 3_739.897_664));
    files.push(("a ring cut flat".to_owned(), RING.to_owned(), 9_738.568_039));
    for (name, z, x) in AXES {
        let text = cut_ball((vec(z), vec(x)), off, unc, true);
        files.push((format!("a cut ball, axis {name}"), text, 448.0 * PI / 3.0));
    }
    let mut cases = Vec::new();
    for (what, file, volume) in files {
        let b = try_read(&file).unwrap_or_else(|e| panic!("{what}: {e}"));
        let written = text(&b.body);
        let again = try_read(&written).unwrap_or_else(|e| panic!("{what}, read back: {e}"));
        assert_eq!(again.body.faces().len(), b.body.faces().len(), "{what}");
        let within = millionth(volume) + 16.0 * PI * off;
        cases.push((format!("{what}, read back"), written, volume, within));
    }
    all_sound(cases);
}

/// A pencil: a cone to its tip, a cylinder and a round end, the cone and the round end each as it
/// should be or with its sense, its loop or both the wrong way round. The faces beside the round
/// end turn its rim before the seam pass, and the pass turns the cone over by its own rim. The two
/// come to one end whichever faces the file lists first.
///
/// With the round end's sense wrong the file is that of a pencil hollowed out by the rest of the
/// ball, which is wider than the pencil: its faces cross, its volume is negative and its shell is
/// turned. It is read so, as with a pencil wide enough for the hollow.
#[test]
fn a_rim_turned_and_a_face_turned_over_come_to_one_end_in_any_order() {
    const HOW: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];
    const ORDERS: [[usize; 3]; 6] = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let profile = [(-8.0, 0.0), (-4.0, 3.0), (4.0, 3.0), (5.0, 0.0)];
    let mut faults = Vec::new();
    for (name, z, x) in AXES {
        let (right, whole) = revolved((vec(z), vec(x)), &profile, 2, false);
        for cone in HOW {
            for ball in HOW {
                let volume = if ball.0 {
                    500.0 * PI / 3.0 - whole
                } else {
                    whole
                };
                let text = turned_over(&right, "CONICAL_SURFACE(", cone);
                let text = turned_over(&text, "SPHERICAL_SURFACE(", ball);
                let shell = text.lines().find(|l| l.contains("CLOSED_SHELL(")).unwrap();
                let (head, rest) = shell.split_once("',(").unwrap();
                let faces: Vec<&str> = rest.trim_end_matches("));").split(',').collect();
                assert_eq!(faces.len(), 3);
                let ends = ORDERS.map(|order| {
                    let listed = order.map(|i| faces[i]).join(",");
                    let text = text.replace(shell, &format!("{head}',({listed}));"));
                    match try_read(&text) {
                        Ok(b) => {
                            let v = measured(&b.body).0;
                            let same = (v - volume).abs() < millionth(volume);
                            let turned = b.notes.iter();
                            let turned = turned
                                .filter(|n| matches!(n, Note::TurnedFace { .. }))
                                .count();
                            if same {
                                format!("right, {turned} turned")
                            } else {
                                format!("wrong, {v}")
                            }
                        }
                        Err(e) => format!("refused, {e}"),
                    }
                });
                if ends.iter().any(|e| *e != ends[0] || e.starts_with("wrong")) {
                    faults.push(format!(
                        "axis {name}, cone {cone:?}, ball {ball:?}: {ends:?}"
                    ));
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// The balls of scx#417 in centimetres: the same numbers, a thousand times the volume.
#[test]
fn the_balls_are_the_same_in_another_unit() {
    let mut cases = Vec::new();
    for (what, text, volume) in balls() {
        let cm = text.replace(".MILLI.,.METRE.", ".CENTI.,.METRE.");
        assert_ne!(cm, text, "{what}");
        let volume = 1000.0 * volume;
        cases.push((format!("{what}, cm"), cm, volume, millionth(volume)));
    }
    all_sound(cases);
}

/// A drum with `n` by `n` round hollows in its top, the flat a hair below their rims, each
/// sphere's axis along x. Every ball asks the one flat, which has a loop for each. With `drilled`
/// every other hollow is a blind hole of radius 3 to z = 1, its wall's sense and loops both wrong.
fn dimpled_drum(n: u32, drilled: bool) -> (String, f64) {
    let (hair, wide) = (1e-4, 10.0 * f64::from(n));
    let mut p = Part::new();
    let top = 4.0 - hair;
    let [low, high] = [-6.0, top].map(|h| p.circle(UP * h, UP, ACROSS, wide));
    let mut bounds = vec![p.marked(high, true, true)];
    let mut taken = 0.0;
    for i in 0..n * n {
        let [at, up] = [i % n, i / n].map(|k| 10.0 * f64::from(k) - 5.0 * f64::from(n - 1));
        let at = ACROSS * at + UP.cross(ACROSS) * up;
        let rim = p.circle(at + UP * 4.0, UP, ACROSS, 3.0);
        bounds.push(p.bound(rim, false));
        if drilled && (i % n + i / n) % 2 == 1 {
            let foot = p.circle(at + UP, UP, ACROSS, 3.0);
            let a = p.axes(at, UP, ACROSS);
            let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},3.)"));
            let round = [p.bound(rim, false), p.bound(foot, true)];
            p.face(&round, wall, true);
            let floor = p.plane(at + UP, UP, ACROSS);
            let b = p.marked(foot, true, true);
            p.face(&[b], floor, true);
            taken += 27.0 * PI;
            continue;
        }
        taken += cap(5.0, 1.0);
        let axes = p.axes(at + UP * 8.0, ACROSS, UP);
        let sphere = p.add(&format!("SPHERICAL_SURFACE('',#{axes},5.)"));
        let b = p.marked(rim, true, true);
        p.face(&[b], sphere, false);
    }
    let flat = p.plane(UP * top, UP, ACROSS);
    p.face(&bounds, flat, true);
    let a = p.axes(Vec3::default(), UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},{wide:?})"));
    let bounds = [p.bound(low, true), p.bound(high, false)];
    p.face(&bounds, wall, true);
    let floor = p.plane(UP * -6.0, UP * -1.0, ACROSS);
    let b = p.marked(low, false, true);
    p.face(&[b], floor, true);
    let volume = wide * wide * PI * (top + 6.0) - taken;
    (p.file(1e-5), volume)
}

/// Many balls that ask one flat a hair off their rims are each right.
#[test]
fn many_hollows_in_a_flat_a_hair_off_are_hollows() {
    let (text, volume) = dimpled_drum(4, false);
    // The strip between the flat and each rim is 1e-4 high.
    all_sound([(
        "16 hollows".to_owned(),
        text,
        volume,
        millionth(volume) + 16.0 * 9.0 * PI * 1e-4,
    )]);
}

/// Hollows and blind holes by turns, every hole's wall turned over: the hollows come in right, each
/// with its own note, though all rest on the same walls.
#[test]
fn hollows_among_holes_with_their_walls_turned_over_are_each_noted() {
    for n in [2, 4, 8] {
        let (text, volume) = dimpled_drum(n, true);
        let b = try_read(&text).unwrap_or_else(|e| panic!("{n}: {e}"));
        let (v, _) = measured(&b.body);
        let hair = f64::from(n * n) * 9.0 * PI * 1e-4;
        assert!((v - volume).abs() < millionth(volume) + hair, "{n}: {v}");
        let mut named = disputed(&b);
        named.sort_unstable();
        named.dedup();
        assert_eq!(named.len(), (n * n / 2) as usize, "{n}: {:?}", b.notes);
        assert_eq!(named.len(), disputed(&b).len(), "{n}");
    }
}

/// The same two turns can bring the body in right: a ball cut flat with its sense wrong, and its
/// flat's sense and loop both wrong, is the ball less the cap. The note stands, the file
/// contradicts itself, but the body has no finding, which would keep a right part from use.
#[test]
fn a_ball_that_comes_in_right_by_two_turns_has_no_finding() {
    for (name, z, x) in AXES {
        let text = cut_ball((vec(z), vec(x)), 0.0, 1e-5, true);
        let text = turned_over(&text, "SPHERICAL_SURFACE(", (true, false));
        let text = turned_over(&text, "=PLANE(", (true, true));
        let b = read_with(name, &text, &ReadOptions::default());
        let (v, _) = measured(&b.body);
        assert!((v - 448.0 * PI / 3.0).abs() < millionth(v), "{name}: {v}");
        assert!(b.findings.list.is_empty(), "{name}: {:?}", b.findings.list);
        let said = |n: &&Note| matches!(n, Note::FaceAndShellTurned { .. });
        assert_eq!(
            b.notes.iter().filter(said).count(),
            1,
            "{name}: {:?}",
            b.notes
        );
    }
}

/// A point two faces of one body both have on the edge between them, no vertex of that edge, is
/// inside neither: the file waits by name.
#[test]
fn a_point_two_faces_of_a_body_share_waits() {
    let mut p = Part::new();
    let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
    let v = p.vertex(UP * 3.0 + UP.cross(ACROSS) * 4.0);
    let sphere = p.sphere(UP, ACROSS, 5.0);
    let bounds = [p.marked(rim, false, true), p.at_vertex(v)];
    p.face(&bounds, sphere, true);
    let plane = p.plane(UP * 3.0, UP, ACROSS);
    let bounds = [p.marked(rim, true, true), p.at_vertex(v)];
    p.face(&bounds, plane, true);
    let e = try_read(&p.file(1e-5)).err().unwrap();
    assert!(e.contains("step_waits_vertex_loop"), "{e}");
}

/// `text` with its `k`th face turned over: its `sense`, the way round of its `bounds`, or both.
fn face_turned(text: &str, k: usize, (sense, bounds): (bool, bool)) -> String {
    let mut lines: Vec<String> = text.lines().map(str::to_owned).collect();
    let faces = (0..lines.len()).filter(|&i| lines[i].contains("=ADVANCED_FACE("));
    let at = faces.clone().nth(k).unwrap();
    let face = lines[at].clone();
    let flip = |l: &str| match l.strip_suffix(".T.);") {
        Some(head) => format!("{head}.F.);"),
        None => format!("{}.T.);", l.strip_suffix(".F.);").unwrap()),
    };
    if sense {
        lines[at] = flip(&face);
    }
    if bounds {
        let list = face
            .split_once("',(")
            .unwrap()
            .1
            .split_once("),#")
            .unwrap()
            .0;
        for id in list.split(',') {
            let i = lines.iter().position(|l| l.starts_with(&format!("{id}=")));
            lines[i.unwrap()] = flip(&lines[i.unwrap()]);
        }
    }
    lines.join("\n") + "\n"
}

/// `text` with the faces of its shell listed the other way round.
fn listed_backwards(text: &str) -> String {
    let shell = text.lines().find(|l| l.contains("CLOSED_SHELL(")).unwrap();
    let (head, rest) = shell.split_once("',(").unwrap();
    let mut faces: Vec<&str> = rest.trim_end_matches("));").split(',').collect();
    faces.reverse();
    text.replace(shell, &format!("{head}',({}));", faces.join(",")))
}

/// Bodies of a ball of radius 5 beside a cylinder or a cone, that beside a flat, each with its
/// volume. The faces are the ball, the wall and the flat.
fn balls_on_walls(axes: (Vec3, Vec3)) -> [(&'static str, String, f64); 3] {
    let ball = 500.0 * PI / 3.0;
    let body = |rims, way| ball_with_wall(axes, rims, way, true);
    [
        (
            "on a post",
            body([(-4.0, 3.0), (-11.0, 3.0)], (true, false)),
            ball - cap(5.0, 1.0) + 63.0 * PI,
        ),
        (
            "on a cone",
            body([(-3.0, 4.0), (-7.0, 1.0)], (true, false)),
            ball - cap(5.0, 2.0) + frustum(4.0, 4.0, 1.0),
        ),
        (
            "drilled blind",
            body([(4.0, 3.0), (0.0, 3.0)], (false, true)),
            ball - cap(5.0, 1.0) - 36.0 * PI,
        ),
    ]
}

/// `text` read, or the refusal's name.
fn volume_of(text: &str) -> Result<f64, String> {
    try_read(text).map(|b| measured(&b.body).0)
}

/// A cylinder or a cone with its sense and its loops both wrong is right in itself and runs the
/// ball's rim the way the ball does. So does the flat beside it, which says that the wall is the one
/// turned over. Taken at its word the wall turned the ball's rim, and a post came in with a dimple,
/// 183.260 for 706.858, closed and with no finding.
#[test]
fn a_ball_keeps_its_side_from_a_wall_turned_over_as_a_whole() {
    let mut faults = Vec::new();
    for (name, z, x) in AXES {
        for (what, text, want) in balls_on_walls((vec(z), vec(x))) {
            // The wall, the flat, and the ball's rim alone: each the one mistake of its file.
            for (k, how) in [(1, (true, true)), (2, (true, true)), (0, (false, true))] {
                let turned = face_turned(&text, k, how);
                for t in [listed_backwards(&turned), turned] {
                    let got = volume_of(&t);
                    if !matches!(got, Ok(v) if (v - want).abs() < millionth(want)) {
                        faults.push(format!("{what}, axis {name}, face {k}: {got:?} for {want}"));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// Where the flat below the post and the ball's rim are both wrong, or the wall between two balls
/// is, as many faces speak for one reading as for the other and the shell comes out against the one
/// taken: the file is refused by name, the wall and the ball it contradicts.
#[test]
fn a_wall_that_nothing_bears_out_is_refused() {
    let wants = |what: &str, text: &str| {
        let e = volume_of(text).expect_err(what);
        assert!(e.contains("step_waits_seamless"), "{what}: {e}");
        assert!(e.contains("contradict"), "{what}: {e}");
    };
    for (name, z, x) in AXES {
        let [(_, post, _), ..] = balls_on_walls((vec(z), vec(x)));
        let both = face_turned(&post, 0, (false, true));
        let both = face_turned(&both, 2, (true, true));
        wants(&format!("a post, axis {name}"), &both);
        let (text, want) = balls_on_a_bar((vec(z), vec(x)));
        assert_eq!(fault(&text, want, millionth(want)), None, "axis {name}");
        wants(
            &format!("two balls, axis {name}"),
            &face_turned(&text, 2, (true, true)),
        );
    }
}

/// A ball standing on a round plate, and its volume. The faces are the ball, the flat round its rim,
/// the plate's wall and its top.
fn ball_on_a_plate((z, x): (Vec3, Vec3)) -> (String, f64) {
    let mut p = Part::new();
    let rim = p.circle(UP * 4.0, UP, ACROSS, 3.0);
    let [low, high] = [4.0, 6.0].map(|h| p.circle(UP * h, UP, ACROSS, 7.0));
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rim, false, true);
    p.face(&[b], sphere, true);
    let plane = p.plane(UP * 4.0, UP * -1.0, ACROSS);
    let bounds = [p.marked(low, false, true), p.bound(rim, true)];
    p.face(&bounds, plane, true);
    let a = p.axes(UP * 4.0, UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},7.)"));
    let bounds = [p.bound(low, true), p.bound(high, false)];
    p.face(&bounds, wall, true);
    let plane = p.plane(UP * 6.0, UP, ACROSS);
    let b = p.marked(high, true, true);
    p.face(&[b], plane, true);
    let want = 500.0 * PI / 3.0 - cap(5.0, 1.0) + 98.0 * PI;
    (p.file(1e-5), want)
}

/// Two balls of radii 5 and 3.25 joined by a cylinder, and their volume. The faces are the two balls
/// and the wall.
fn balls_on_a_bar((z, x): (Vec3, Vec3)) -> (String, f64) {
    let mut p = Part::new();
    let rims = [4.0, 11.0].map(|h| p.circle(UP * h, UP, ACROSS, 3.0));
    for (i, (h, r)) in [(0.0, 5.0), (12.25, 3.25)].into_iter().enumerate() {
        let a = p.axes(UP * h, z, x);
        let ball = p.add(&format!("SPHERICAL_SURFACE('',#{a},{r:?})"));
        let b = p.marked(rims[i], i == 1, true);
        p.face(&[b], ball, true);
    }
    let a = p.axes(UP * 4.0, UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},3.)"));
    let bounds = [p.bound(rims[0], true), p.bound(rims[1], false)];
    p.face(&bounds, wall, true);
    let want = whole_ball(5.0) - cap(5.0, 1.0) + whole_ball(3.25) - cap(3.25, 2.0) + 63.0 * PI;
    (p.file(1e-5), want)
}

fn whole_ball(r: f64) -> f64 {
    4.0 * PI * r * r * r / 3.0
}

/// A ball standing on a round plate, one face of the plate with its sense, its loops or both wrong:
/// it is the ball and the plate whichever way the sphere's axes point. With the wrong sense on the
/// flat round the ball's rim it came in as its cap where they lay along the plate, 293.215 for
/// 816.814, closed and with no finding.
#[test]
fn a_ball_on_a_plate_with_a_wrong_face_is_the_ball_and_the_plate() {
    let mut faults = Vec::new();
    for (name, z, x) in AXES {
        let (text, want) = ball_on_a_plate((vec(z), vec(x)));
        for k in 1..4 {
            for how in [(true, false), (false, true), (true, true)] {
                // A wall that contradicts itself is refused, as without a ball.
                if k == 2 && how != (true, true) {
                    continue;
                }
                let got = volume_of(&face_turned(&text, k, how));
                if !matches!(got, Ok(v) if (v - want).abs() < millionth(want)) {
                    faults.push(format!("axis {name}, face {k}, {how:?}: {got:?}"));
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// The faces whose side the read says is in doubt.
fn disputed(b: &Built) -> Vec<u64> {
    let faces = b.notes.iter().filter_map(|n| match n {
        Note::SideInDoubt { face, .. } => Some(*face),
        _ => None,
    });
    faces.collect()
}

/// `text` read: its volume and its [`disputed`] faces, or `None` refused.
fn outcome(text: &str) -> Option<(f64, Vec<u64>)> {
    let b = try_read(text).ok()?;
    let mut faces = disputed(&b);
    faces.sort_unstable();
    Some((measured(&b.body).0, faces))
}

/// What is wrong with the read of a file of balls and what they stand on, `count` of its faces
/// turned over in their sense, their loops or both. `text` is the file with none turned and `want`
/// its volume; its first faces are the balls, of the radii `balls`, the others exact.
///
/// Two readings are tried of each ball: the side of its rim that was meant, and the other, which
/// takes the whole ball from the volume. Both are closed and sound. A flat, a cylinder or a cone whose
/// sense and loops agree, both written right or both wrong, supports one: with the rim run against
/// it, the ball's sense says which side the face is. The body meant may come in unsaid. Another
/// may only where no such face supports a side that was not taken; else the ball's face is to be
/// named, or the file refused. And that is so whichever way the shell lists its faces.
fn unsaid(what: &str, text: &str, want: f64, balls: &[f64], count: u32) -> Vec<String> {
    const HOW: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];
    let entities: Vec<u64> = text
        .lines()
        .filter(|l| l.contains("=ADVANCED_FACE("))
        .map(|l| l[1..].split('=').next().unwrap().parse().unwrap())
        .collect();
    let faces = entities.len();
    let mut faults = Vec::new();
    for code in 0..4usize.pow(u32::try_from(faces).unwrap()) {
        let wrong: Vec<_> = (0..faces).map(|k| HOW[(code >> (2 * k)) & 3]).collect();
        let turned = wrong.iter().filter(|&&how| how != HOW[0]).count();
        if u32::try_from(turned).unwrap() != count {
            continue;
        }
        let mut t = text.to_owned();
        for (k, &how) in wrong.iter().enumerate() {
            t = face_turned(&t, k, how);
        }
        let got = outcome(&t);
        let back = outcome(&listed_backwards(&t));
        let alike = match (&got, &back) {
            (Some((v, w)), Some((u, x))) => (v - u).abs() < millionth(want) && w == x,
            (a, b) => a.is_none() && b.is_none(),
        };
        if !alike {
            faults.push(format!(
                "{what}, {wrong:?}: {got:?}, listed backwards {back:?}"
            ));
        }
        let Some((v, named)) = got else { continue };
        // Which balls have the other side: bit by bit, the volumes all apart.
        let other = |set: usize, i: usize| (set >> i) & 1 == 1;
        let taken = (0..1usize << balls.len()).find(|&set| {
            let gone = balls.iter().enumerate().filter(|&(i, _)| other(set, i));
            let volume = want - gone.map(|(_, &r)| whole_ball(r)).sum::<f64>();
            (volume.abs() - v).abs() < millionth(want)
        });
        let Some(taken) = taken else {
            faults.push(format!("{what}, {wrong:?}: {v} is no reading"));
            continue;
        };
        if taken == 0 {
            continue;
        }
        for i in 0..balls.len() {
            let sense = wrong[i].0;
            let supported = wrong[balls.len()..]
                .iter()
                .any(|&(s, l)| s == l && (sense != s) != other(taken, i));
            if supported && !named.contains(&entities[i]) {
                faults.push(format!("{what}, {wrong:?}: {v} for {want}, unsaid"));
            }
        }
    }
    faults
}

/// The files with any two faces of a ball and what it stands on written wrong come in as the body
/// meant, or with a warning where another is taken against a face that supports it, or not at all
/// ([`unsaid`]).
#[test]
fn a_ball_with_two_wrong_faces_beside_it_is_never_another_body_unsaid() {
    let mut faults = Vec::new();
    for (name, z, x) in [AXES[0], AXES[2]] {
        let axes = (vec(z), vec(x));
        for (what, text, want) in balls_on_walls(axes) {
            faults.extend(unsaid(
                &format!("{what}, axis {name}"),
                &text,
                want,
                &[5.0],
                2,
            ));
        }
        let (text, want) = balls_on_a_bar(axes);
        faults.extend(unsaid(
            &format!("a bar, axis {name}"),
            &text,
            want,
            &[5.0, 3.25],
            2,
        ));
        let (text, want) = ball_on_a_plate(axes);
        faults.extend(unsaid(
            &format!("a plate, axis {name}"),
            &text,
            want,
            &[5.0],
            2,
        ));
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// So do those with three wrong faces of a ball on a plate.
#[test]
fn a_ball_on_a_plate_with_three_wrong_faces_is_never_another_body_unsaid() {
    let mut faults = Vec::new();
    for (name, z, x) in [AXES[0], AXES[2]] {
        let (text, want) = ball_on_a_plate((vec(z), vec(x)));
        faults.extend(unsaid(&format!("axis {name}"), &text, want, &[5.0], 3));
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// The post of [`balls_on_walls`] with its wall in two pieces that meet at z = -7.5, the upper and
/// the lower turned over as `turned` says. The faces are the ball, the two pieces and the foot.
fn split_post(axes: (Vec3, Vec3), turned: [bool; 2]) -> String {
    let mut p = Part::new();
    let rims = [-4.0, -7.5, -11.0].map(|h| p.circle(UP * h, UP, ACROSS, 3.0));
    let sphere = p.sphere(axes.0, axes.1, 5.0);
    let b = p.marked(rims[0], true, true);
    p.face(&[b], sphere, true);
    for i in [0, 1] {
        let a = p.axes(UP * -11.0, UP, ACROSS);
        let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},3.)"));
        let bounds = [p.bound(rims[i + 1], true), p.bound(rims[i], false)];
        p.face(&bounds, wall, true);
    }
    let foot = p.plane(UP * -11.0, UP * -1.0, ACROSS);
    let b = p.marked(rims[2], false, true);
    p.face(&[b], foot, true);
    let mut text = p.file(1e-5);
    for (k, _) in turned.iter().enumerate().filter(|&(_, &t)| t) {
        text = face_turned(&text, 1 + k, (true, true));
    }
    text
}

/// How a wall is cut into faces bears on what the file is read as. The wall of a post turned over in
/// one piece is outvoted by the foot and the ball. In two pieces, the piece at the ball alone turned
/// is too, by the other piece. Both turned, each bears nothing out for the other and the piece at the
/// ball has only the ball against it, so the file is refused.
#[test]
fn a_post_with_its_wall_in_two_pieces_is_the_post_or_refused() {
    let want = 500.0 * PI / 3.0 - cap(5.0, 1.0) + 63.0 * PI;
    for (name, z, x) in AXES {
        let axes = (vec(z), vec(x));
        let [(_, whole, _), ..] = balls_on_walls(axes);
        let right = |what: &str, text: &str, noted: usize| {
            let (v, named) = outcome(text).unwrap_or_else(|| panic!("{what}, axis {name}"));
            assert!(
                (v - want).abs() < millionth(want),
                "{what}, axis {name}: {v}"
            );
            assert_eq!(named.len(), noted, "{what}, axis {name}");
        };
        for listed in [str::to_owned, listed_backwards] {
            right("as meant", &listed(&split_post(axes, [false; 2])), 0);
            right("in one", &listed(&face_turned(&whole, 1, (true, true))), 1);
            right("the upper", &listed(&split_post(axes, [true, false])), 1);
            let both = volume_of(&listed(&split_post(axes, [true; 2])));
            let refused = |e: &String| e.contains("contradict") && e.contains("beside it");
            assert!(
                both.as_ref().is_err_and(refused),
                "both, axis {name}: {both:?}"
            );
        }
    }
}

/// A bulging post with its foot turned over, one wrong face: the foot is right in itself and is all
/// that tells, so the file is as much the dimpled post with the ball and the wall wrong. It is
/// refused, naming the ball and the foot.
#[test]
fn a_ball_on_a_bulging_post_whose_foot_is_turned_over_is_refused() {
    for kind in [Barrel::Spline, Barrel::Swapped, Barrel::Turned] {
        let text = ball_on_a_barrel((ACROSS, UP), kind, [true, false], false, true);
        let faces: Vec<&str> = text
            .lines()
            .filter(|l| l.contains("=ADVANCED_FACE("))
            .map(|l| l.split('=').next().unwrap())
            .collect();
        let named = format!(
            "the loops of face {} contradict those of face {},",
            faces[0], faces[2]
        );
        let turned = face_turned(&text, 2, (true, true));
        for t in [listed_backwards(&turned), turned] {
            let got = volume_of(&t);
            let refused = |e: &String| e.contains(&named) && e.contains("step_waits_seamless");
            assert!(got.as_ref().is_err_and(refused), "{kind:?}: {got:?}");
        }
    }
}

/// A ball of radius 5 on a post of radius 4 that stands on a spindle torus's apple of radii 3 and 5
/// about the post's axis, as a body or, `void` saying how its shell runs, as the hollow of a drum;
/// and the volume. The faces are the ball, the wall and the apple.
fn ball_on_an_apple(
    (z, x): (Vec3, Vec3),
    void: Option<bool>,
    wrong: [(bool, bool); 3],
) -> (String, f64) {
    // The apple's rim, about its middle: 3 + 5 cos a = 4 at the height 5 sin a.
    let up = 24.0_f64.sqrt();
    let (top, foot) = (-3.0, -8.0);
    let body = void != Some(false);
    let mut p = Part::new();
    let rims = [top, foot].map(|h| p.circle(UP * h, UP, ACROSS, 4.0));
    let sphere = p.sphere(z, x, 5.0);
    let b = p.marked(rims[0], body, true);
    p.face(&[b], sphere, body);
    let a = p.axes(UP * foot, UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},4.)"));
    let bounds = [p.bound(rims[1], body), p.bound(rims[0], !body)];
    p.face(&bounds, wall, body);
    let a = p.axes(UP * (foot - up), UP, ACROSS);
    let apple = p.add(&format!("TOROIDAL_SURFACE('',#{a},3.,5.)"));
    let b = p.marked(rims[1], !body, true);
    p.face(&[b], apple, body);
    // Discs of radius 3 + s, s = sqrt(25 - h^2), up to the rim, less the dimple of radius 3 - s
    // under the lower pole.
    let under = |h: f64| (h * (25.0 - h * h).max(0.0).sqrt() + 25.0 * fmath::asin(h / 5.0)) / 2.0;
    let disc = |h: f64, side: f64| 34.0 * h - h * h * h / 3.0 + side * 6.0 * under(h);
    let round = disc(up, 1.0) - disc(-5.0, 1.0) - (disc(-4.0, -1.0) - disc(-5.0, -1.0));
    let volume = 500.0 * PI / 3.0 - cap(5.0, 2.0) + 80.0 * PI + PI * round;
    let whole = if let Some(reversed) = void {
        p.void(reversed);
        drum(&mut p, [-20.0, 12.0]);
        3200.0 * PI - volume
    } else {
        volume
    };
    let mut text = p.file(1e-5);
    for (k, how) in wrong.into_iter().enumerate() {
        text = face_turned(&text, k, how);
    }
    (text, whole)
}

/// A spindle torus's apple closes all round as a ball does, and tells nothing of a ball further on.
/// With any of the faces written wrong the body is the one meant, or another of the four whose faces
/// say so, or refused. Another is unsaid only where the wall, right in itself or turned over, does not
/// support a side that was not taken ([`unsaid`]). So it is as a void, whose shell may run either way,
/// and whichever way the shell lists its faces.
#[test]
fn a_ball_on_a_post_on_an_apple_is_never_another_body_unsaid() {
    const HOW: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];
    // The whole apple: discs of radius 3 + s, less the two dimples of radius 3 - s.
    let whole = PI * (2.0 * (170.0 - 125.0 / 3.0) + 75.0 * PI)
        - 2.0 * PI * (34.0 - 61.0 / 3.0 - 6.0 * dimple());
    let mut faults = Vec::new();
    for (name, z, x) in [AXES[0], AXES[2]] {
        for void in [None, Some(true), Some(false)] {
            for code in 0..32 {
                let wrong = [HOW[code & 3], HOW[3 * ((code >> 2) & 1)], HOW[code >> 3]];
                let (text, want) = ball_on_an_apple((vec(z), vec(x)), void, wrong);
                let what = format!("axis {name}, void {void:?}, {wrong:?}");
                let (got, back) = (outcome(&text), outcome(&listed_backwards(&text)));
                let alike = match (&got, &back) {
                    (Some((v, w)), Some((u, x))) => (v - u).abs() < millionth(want) && w == x,
                    (a, b) => a.is_none() && b.is_none(),
                };
                if !alike {
                    faults.push(format!("{what}: {got:?}, listed backwards {back:?}"));
                }
                let Some((v, named)) = got else {
                    if wrong == [HOW[0]; 3] {
                        faults.push(format!("{what}: refused"));
                    }
                    continue;
                };
                // The ball and the apple, each the other side of its rim or not. A void's volume is
                // what it takes of the drum.
                let drum = 3200.0 * PI;
                let solid = |v: f64| if void.is_some() { drum - v } else { v };
                let taken = (0..4).find(|set| {
                    let gone = f64::from(set & 1) * whole_ball(5.0) + f64::from(set >> 1) * whole;
                    ((solid(want) - gone).abs() - solid(v)).abs() < millionth(want)
                });
                let Some(taken) = taken else {
                    faults.push(format!("{what}: {v} is no reading"));
                    continue;
                };
                let faces: Vec<u64> = text
                    .lines()
                    .filter(|l| l.contains("=ADVANCED_FACE("))
                    .map(|l| l[1..].split('=').next().unwrap().parse().unwrap())
                    .collect();
                for (bit, k) in [(1, 0), (2, 2)] {
                    let supported = (wrong[k].0 != wrong[1].0) != (taken & bit != 0);
                    if taken != 0 && supported && !named.contains(&faces[k]) {
                        faults.push(format!("{what}: {v} for {want}, face {k} unsaid"));
                    }
                }
            }
        }
    }
    assert!(faults.is_empty(), "{}", faults.join("\n"));
}

/// The integral of `sqrt(25 - h^2)` from 4 to 5.
fn dimple() -> f64 {
    (12.5 * PI - 12.0 - 25.0 * fmath::asin(0.8)) / 2.0
}

/// The post of [`balls_on_walls`] with its foot in one piece or in two halves on one plane, both
/// turned over as `foot` says, the ball and the wall as `turned` does.
fn post_on_halves(halves: bool, turned: [(bool, bool); 2], foot: (bool, bool)) -> String {
    let mut p = Part::new();
    let rim = p.circle(UP * -4.0, UP, ACROSS, 3.0);
    let sphere = p.sphere(ACROSS, UP, 5.0);
    let b = p.marked(rim, true, true);
    p.face(&[b], sphere, true);
    let at = UP * -11.0;
    let ends = [1.0, -1.0].map(|s| p.vertex(at + ACROSS * (3.0 * s)));
    let arcs = [[0, 1], [1, 0]].map(|[a, b]| p.arc([ends[a], ends[b]], (at, UP, ACROSS), 3.0));
    let a = p.axes(at, UP, ACROSS);
    let wall = p.add(&format!("CYLINDRICAL_SURFACE('',#{a},3.)"));
    let low = p.round(&[(arcs[0], true), (arcs[1], true)], false);
    let bounds = [low, p.bound(rim, false)];
    p.face(&bounds, wall, true);
    let across = p.line(ends, at + ACROSS * 3.0, at - ACROSS * 3.0);
    let pieces: &[&[(u32, bool)]] = if halves {
        &[
            &[(arcs[0], false), (across, true)],
            &[(across, false), (arcs[1], false)],
        ]
    } else {
        &[&[(arcs[1], false), (arcs[0], false)]]
    };
    for l in pieces {
        let plane = p.plane(at, UP * -1.0, ACROSS);
        let b = p.round(l, true);
        p.face(&[b], plane, true);
    }
    let mut text = p.file(1e-5);
    for (k, how) in turned.into_iter().enumerate() {
        text = face_turned(&text, k, how);
    }
    for k in 0..pieces.len() {
        text = face_turned(&text, 2 + k, foot);
    }
    text
}

/// A flat in two halves says what it says in one piece: the halves are not counted as two.
#[test]
fn a_flat_in_two_halves_counts_as_one() {
    const HOW: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];
    let want = 500.0 * PI / 3.0 - cap(5.0, 1.0) + 63.0 * PI;
    for ball in HOW {
        for wall in [(false, false), (true, true)] {
            for foot in [(false, false), (true, true)] {
                let what = format!("ball {ball:?}, wall {wall:?}, foot {foot:?}");
                let [whole, halves] =
                    [false, true].map(|h| outcome(&post_on_halves(h, [ball, wall], foot)));
                match (whole, halves) {
                    (Some((v, w)), Some((u, x))) => {
                        assert!((v - u).abs() < millionth(want), "{what}: {v}, {u}");
                        assert_eq!(w, x, "{what}");
                    }
                    (a, b) => assert_eq!(a, b, "{what}"),
                }
            }
        }
    }
}

/// A post whose wall is turned over reads as the ball and the post by a count of the faces beside
/// the wall, and the dimpled post was possible: the read says so, also where the import heals.
#[test]
fn a_side_read_by_a_count_is_warned_of() {
    let [(_, text, want), ..] = balls_on_walls((ACROSS, UP));
    let faces: Vec<u64> = text
        .lines()
        .filter(|l| l.contains("=ADVANCED_FACE("))
        .map(|l| l[1..].split('=').next().unwrap().parse().unwrap())
        .collect();
    let note = Note::SideInDoubt {
        face: faces[0],
        beside: faces[1],
    };
    let turned = face_turned(&text, 1, (true, true));
    for opts in [ReadOptions::default(), ReadOptions::default().healing()] {
        let b = read_with("a post", &turned, &opts);
        let (v, _) = measured(&b.body);
        assert!((v - want).abs() < millionth(want), "{v}");
        assert!(b.notes.contains(&note), "{:?}", b.notes);
        let b = read_with("a post", &text, &opts);
        assert!(disputed(&b).is_empty(), "{:?}", b.notes);
    }
}

/// A rod with a domed end and a flat one, the dome's rim and the flat both written wrong, or the
/// rod's wall alone. The wall runs into the dome's ball and comes out of it at the other end, so
/// the ball less the rod, which the first file could mean too, is no body: it is the rod.
#[test]
fn a_domed_rod_is_never_a_hollow_in_its_ball() {
    for (name, z, x) in AXES {
        for foot in [-3.0, -5.0, -9.0] {
            let rims = [(4.0, 3.0), (foot, 3.0)];
            let text = ball_with_wall((vec(z), vec(x)), rims, (true, false), true);
            let rod = 9.0 * PI * (4.0 - foot) + cap(5.0, 1.0);
            let both = face_turned(&text, 0, (false, true));
            let both = face_turned(&both, 2, (true, true));
            for (what, t) in [
                ("wall", face_turned(&text, 1, (true, true))),
                ("both", both),
            ] {
                let got = volume_of(&t);
                let right = matches!(got, Ok(v) if (v - rod).abs() < millionth(rod));
                // To z = -3 the rod lies in the ball, and its hollow is a body.
                let hollow = foot == -3.0 && what == "both";
                assert!(
                    right || hollow,
                    "{what}, axis {name}, {foot}: {got:?} for {rod}"
                );
            }
        }
    }
}

/// The bodies of the walls turned over, written and read back, are the same.
#[test]
fn a_ball_on_a_wall_turned_over_is_written_and_read_back() {
    for (what, text_of, want) in balls_on_walls((ACROSS, UP)) {
        let b = try_read(&face_turned(&text_of, 1, (true, true))).unwrap();
        let written = text(&b.body);
        assert_eq!(fault(&written, want, millionth(want)), None, "{what}");
    }
}

/// A ball of radius 5 as a rational spline about `z` from `x`, its poles on `z`, closed round its
/// first parameter or, `swapped`, its second.
fn spline_ball(p: &mut Part, (z, x): (Vec3, Vec3), swapped: bool) -> u32 {
    let half = [(0.0, -1.0), (1.0, -1.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let square = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let weight = |i: usize| if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
    let at = |(c, s): (f64, f64), (r, h): (f64, f64)| ((x * c + z.cross(x) * s) * r + z * h) * 5.0;
    let net = |i: usize, j: usize| (at(square[i], half[j]), weight(i) * weight(j));
    let round = ("(3,2,2,2,3)", "(0.,1.,2.,3.,4.)");
    let along = ("(3,2,3)", "(0.,1.,2.)");
    if swapped {
        let rows: Vec<Vec<_>> = (0..5)
            .map(|j| (0..9).map(|i| net(i, j)).collect())
            .collect();
        p.net(&rows, [along, round])
    } else {
        let rows: Vec<Vec<_>> = (0..9)
            .map(|i| (0..5).map(|j| net(i, j)).collect())
            .collect();
        p.net(&rows, [round, along])
    }
}

/// The ball of [`spline_ball`] cut flat `h` above its middle, the flat `off` past the rim.
fn spline_ball_cut(axes: (Vec3, Vec3), swapped: bool, h: f64, off: f64) -> String {
    let mut p = Part::new();
    let rim = p.circle(UP * h, UP, ACROSS, (25.0 - h * h).sqrt());
    let ball = spline_ball(&mut p, axes, swapped);
    let b = p.marked(rim, false, true);
    p.face(&[b], ball, !swapped);
    let plane = p.plane(UP * (h + off), UP, ACROSS);
    let b = p.marked(rim, true, true);
    p.face(&[b], plane, true);
    p.file(1e-5)
}

/// The spline's axes with its poles square to the cut, across it and in between, its start on
/// either side of the rim, across it and clear of it.
fn spline_axes() -> Vec<(String, (Vec3, Vec3))> {
    let mut out = Vec::new();
    for lean in [0.0, 0.3, 0.7, 0.93, 1.2, FRAC_PI_2] {
        for turn in [0.0, 0.4, FRAC_PI_2, PI, 4.0] {
            let (s, c) = fmath::sin_cos(lean);
            let z = ACROSS * s + UP * c;
            let (e, f) = (ACROSS * c - UP * s, Vec3::new(0.0, 1.0, 0.0));
            let (s, c) = fmath::sin_cos(turn);
            out.push((
                format!("lean {lean:.2}, turn {turn:.2}"),
                (z, e * c + f * s),
            ));
        }
    }
    out
}

/// A ball written as a rational spline is cut as the sphere is, whichever way the line through its
/// poles lies to the cut and wherever the spline starts round it. Along the cut it came in as the
/// cap, 54.454 for 469.145, closed and with no finding.
#[test]
fn a_ball_on_a_spline_is_the_ball_less_the_cap_wherever_its_poles_are() {
    let mut cases = Vec::new();
    for (what, axes) in spline_axes() {
        for swapped in [false, true] {
            for (h, off) in [(-3.0, 0.0), (1.0, 0.0), (3.0, 0.0), (3.0, 1e-5), (4.9, 0.0)] {
                let volume = 500.0 * PI / 3.0 - cap(5.0, 5.0 - h);
                cases.push((
                    format!("{what}, swapped {swapped}, h {h}, off {off}"),
                    spline_ball_cut(axes, swapped, h, off),
                    volume,
                    millionth(volume) + 16.0 * PI * off,
                ));
            }
        }
    }
    all_sound(cases);
}

/// A flat or a ball written with one mistake reads on the spline as it does on the sphere.
#[test]
fn a_mistake_beside_a_ball_on_a_spline_reads_as_beside_a_sphere() {
    let axes = (ACROSS, UP);
    for swapped in [false, true] {
        for k in [0, 1] {
            for how in [(true, false), (false, true), (true, true)] {
                let what = format!("swapped {swapped}, face {k}, {how:?}");
                let spline = spline_ball_cut(axes, swapped, 3.0, 0.0);
                let [a, b] = [cut_ball(axes, 0.0, 1e-5, true), spline]
                    .map(|t| volume_of(&face_turned(&t, k, how)).ok());
                match (a, b) {
                    (Some(a), Some(b)) => assert!((a - b).abs() < millionth(a), "{what}: {a}, {b}"),
                    (a, b) => assert_eq!(a, b, "{what}"),
                }
            }
        }
    }
}

/// A ball on a spline written and read back is the same body.
#[test]
fn a_ball_on_a_spline_is_written_and_read_back() {
    let volume = 500.0 * PI / 3.0 - cap(5.0, 2.0);
    for swapped in [false, true] {
        let b = try_read(&spline_ball_cut((ACROSS, UP), swapped, 3.0, 0.0)).unwrap();
        let written = text(&b.body);
        assert_eq!(
            fault(&written, volume, millionth(volume)),
            None,
            "{swapped}"
        );
    }
}

/// A ball on a spline and an exact ball that meet, no other face beside them: joined, or the lens
/// in both. Nothing proves that the two cross, so the joined ones are refused by name; they came in
/// as the lens or as one scooped out by the other.
#[test]
fn a_ball_on_a_spline_that_meets_a_ball_is_never_the_wrong_side() {
    for (what, axes) in spline_axes() {
        for joined in [true, false] {
            let mut p = Part::new();
            let rim = p.circle(UP * 3.0, UP, ACROSS, 4.0);
            let ball = spline_ball(&mut p, axes, false);
            let b = p.marked(rim, !joined, true);
            p.face(&[b], ball, true);
            let a = p.axes(UP * 6.0, ACROSS, UP);
            let upper = p.add(&format!("SPHERICAL_SURFACE('',#{a},5.)"));
            let b = p.marked(rim, joined, true);
            p.face(&[b], upper, true);
            let text = p.file(1e-5);
            if joined {
                let e = volume_of(&text).expect_err(&what);
                assert!(e.contains("step_waits_seamless"), "{what}: {e}");
            } else {
                let lens = 2.0 * cap(5.0, 2.0);
                assert_eq!(fault(&text, lens, millionth(lens)), None, "{what}");
            }
        }
    }
}
