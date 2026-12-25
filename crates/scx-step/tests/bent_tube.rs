// Written for solidcorex. Apache-2.0.
//! Tubes and rods bent through several torus faces, some with their loops written the wrong way
//! round, read whole whichever they are and in whatever order the file lists them (the pin's
//! #35252: `patch_beside` and `kin_agree`, `assembly/seams.rs`; its tests are
//! `kernel-solidcore/src/step_in/tests.rs::a_tube_bent_through_two_torus_faces_imports_whole_
//! whichever_loop_disagrees` and `a_rod_bent_through_three_to_five_torus_faces_imports_whole_
//! whichever_loops_disagree`). Every file is written here.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_p21::parse;
use scx_step::{ReadOptions, SolidOrSheet, import};

type V = [f64; 3];

/// The radius of the centre line.
const BEND: f64 = 30.0;

/// A tube bent round the z axis through (0, -30, 0): its centre line is the circle of radius 30
/// there, from (0, 0, 0) clockwise about +z through each angle of `bends` in turn.
#[derive(Clone, Copy)]
struct Tube<'a> {
    /// The walls' radii, the outer one first; with one it is a solid rod.
    walls: &'a [f64],
    bends: &'a [f64],
    /// How many faces go round each wall of each bend, side by side: one, with a seam edge along
    /// the bend, or more, each a patch of its torus with no seam.
    cuts: usize,
    /// The tube angle of the first line along the walls: 0 on the outer equator, rising to +z.
    seam: f64,
    /// Which faces of the innermost wall, bend by bend and round the tube in each, have their
    /// loop the way round that disagrees with their `same_sense`.
    against: u32,
    /// Whether the last bend ends where the first starts: a ring, with no flat ends.
    ring: bool,
}

/// One face of the file: its bounds, each its kind and its edges with the way each is run, its
/// surface and its `same_sense`.
type Face = (Vec<(&'static str, Vec<(usize, bool)>)>, usize, bool);

#[derive(Default)]
struct Lines(Vec<String>);

impl Lines {
    fn add(&mut self, body: String) -> usize {
        self.0.push(format!("#{}={body};\n", self.0.len() + 1));
        self.0.len()
    }

    fn point(&mut self, p: V) -> usize {
        self.add(format!(
            "CARTESIAN_POINT('',({:.16},{:.16},{:.16}))",
            p[0], p[1], p[2]
        ))
    }

    fn frame(&mut self, origin: V, axis: V, x: V) -> usize {
        let o = self.point(origin);
        let [a, x] = [axis, x].map(|d| {
            self.add(format!(
                "DIRECTION('',({:.16},{:.16},{:.16}))",
                d[0], d[1], d[2]
            ))
        });
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{a},#{x})"))
    }

    fn circle(&mut self, frame: usize, r: f64, [from, to]: [usize; 2]) -> usize {
        let c = self.add(format!("CIRCLE('',#{frame},{r:.16})"));
        self.add(format!("EDGE_CURVE('',#{from},#{to},#{c},.T.)"))
    }

    fn face(&mut self, (bounds, surface, sense): &Face) -> usize {
        let tf = |t: bool| if t { 'T' } else { 'F' };
        let mut ids = Vec::new();
        for (kind, uses) in bounds {
            let oriented: Vec<String> = uses
                .iter()
                .map(|&(e, s)| {
                    let o = self.add(format!("ORIENTED_EDGE('',*,*,#{e},.{}.)", tf(s)));
                    format!("#{o}")
                })
                .collect();
            let l = self.add(format!("EDGE_LOOP('',({}))", oriented.join(",")));
            ids.push(format!("#{}", self.add(format!("{kind}('',#{l},.T.)"))));
        }
        self.add(format!(
            "ADVANCED_FACE('',({}),#{surface},.{}.)",
            ids.join(","),
            tf(*sense)
        ))
    }
}

fn off(p: V, d: V, s: f64) -> V {
    [p[0] + d[0] * s, p[1] + d[1] * s, p[2] + d[2] * s]
}

fn turned(uses: &mut [(usize, bool)]) {
    uses.reverse();
    for u in uses {
        u.1 = !u.1;
    }
}

impl Tube<'_> {
    /// The faces of the innermost wall.
    fn inner(&self) -> usize {
        self.bends.len() * self.cuts
    }

    fn faces(&self) -> usize {
        self.inner() * self.walls.len() + if self.ring { 0 } else { 2 }
    }

    /// By Pappus, a section's area and its perimeter times the centre line's length; the area
    /// with both ends.
    fn volume_and_area(&self) -> [f64; 2] {
        let length = BEND * self.bends.iter().sum::<f64>();
        let hole = self.walls.get(1).copied().unwrap_or(0.0);
        let section = PI * (self.walls[0] * self.walls[0] - hole * hole);
        let ends = if self.ring { 0.0 } else { 2.0 * section };
        let round: f64 = self.walls.iter().map(|r| TAU * r).sum();
        [section * length, round * length + ends]
    }

    /// The file, its faces made and listed in the order of `order`. The outer wall's faces look
    /// out of the tube, the way their tori's normals point; the inner wall's look into it
    /// (`same_sense` false).
    fn step(&self, order: &[usize]) -> String {
        let mut w = Lines::default();
        let (centre, z) = ([0.0, -BEND, 0.0], [0.0, 0.0, 1.0]);
        let (bends, cuts) = (self.bends.len(), self.cuts);
        let mut longitudes = vec![FRAC_PI_2];
        for b in self.bends {
            longitudes.push(longitudes[longitudes.len() - 1] - b);
        }
        let sections = if self.ring { bends } else { bends + 1 };
        // Out from the axis at a longitude, and the way the tube runs as the longitude falls.
        let radial = |u: f64| [fmath::cos(u), fmath::sin(u), 0.0];
        let back = |u: f64| [fmath::sin(u), -fmath::cos(u), 0.0];
        let angle = |i: usize| self.seam + TAU * i as f64 / cuts as f64;
        // By wall: the arcs round the tube at each section, the way the tube angle grows, and the
        // lines along each bend the way the longitude grows, from the bend's far end.
        let mut arcs = vec![vec![Vec::new(); sections]; self.walls.len()];
        let mut along = vec![vec![Vec::new(); bends]; self.walls.len()];
        for (wi, &r) in self.walls.iter().enumerate() {
            let mut corners = Vec::new();
            for (k, &u) in longitudes.iter().take(sections).enumerate() {
                let middle = off(centre, radial(u), BEND);
                let out = |a: f64| off(off([0.0; 3], radial(u), fmath::cos(a)), z, fmath::sin(a));
                let at: Vec<usize> = (0..cuts)
                    .map(|i| {
                        let p = w.point(off(middle, out(angle(i)), r));
                        w.add(format!("VERTEX_POINT('',#{p})"))
                    })
                    .collect();
                for i in 0..cuts {
                    let f = w.frame(middle, back(u), out(self.seam));
                    let e = w.circle(f, r, [at[i], at[(i + 1) % cuts]]);
                    arcs[wi][k].push(e);
                }
                corners.push(at);
            }
            for j in 0..bends {
                for i in 0..cuts {
                    let a = angle(i);
                    let f = w.frame(off(centre, z, r * fmath::sin(a)), z, [1.0, 0.0, 0.0]);
                    let ends = [corners[(j + 1) % sections][i], corners[j][i]];
                    let e = w.circle(f, BEND + r * fmath::cos(a), ends);
                    along[wi][j].push(e);
                }
            }
        }
        let mut faces: Vec<Face> = Vec::new();
        for (wi, &r) in self.walls.iter().enumerate() {
            let outer = wi == 0;
            for j in 0..bends {
                for i in 0..cuts {
                    let f = w.frame(centre, z, [1.0, 0.0, 0.0]);
                    let torus = w.add(format!("TOROIDAL_SURFACE('',#{f},{BEND:.1},{r:.1})"));
                    // Counter-clockwise about the torus's normal, out of the tube.
                    let (near, far) = (arcs[wi][j][i], arcs[wi][(j + 1) % sections][i]);
                    let (low, high) = (along[wi][j][i], along[wi][j][(i + 1) % cuts]);
                    let mut uses = vec![(low, true), (near, true), (high, false), (far, false)];
                    let wrong =
                        wi + 1 == self.walls.len() && self.against >> (j * cuts + i) & 1 == 1;
                    if outer == wrong {
                        turned(&mut uses);
                    }
                    faces.push((vec![("FACE_BOUND", uses)], torus, outer));
                }
            }
        }
        // The arcs run counter-clockwise about the way the longitude falls: clockwise about the
        // first end's normal, which points the other way, and counter-clockwise about the last's.
        for k in if self.ring { vec![] } else { vec![0, bends] } {
            let u = longitudes[k];
            let normal = off([0.0; 3], back(u), if k == 0 { -1.0 } else { 1.0 });
            let f = w.frame(off(centre, radial(u), BEND), normal, z);
            let plane = w.add(format!("PLANE('',#{f})"));
            let bounds = (0..self.walls.len())
                .map(|wi| {
                    let mut uses: Vec<_> = arcs[wi][k].iter().map(|&e| (e, true)).collect();
                    if (wi == 0) == (k == 0) {
                        turned(&mut uses);
                    }
                    let kind = ["FACE_OUTER_BOUND", "FACE_BOUND"][wi.min(1)];
                    (kind, uses)
                })
                .collect();
            faces.push((bounds, plane, true));
        }
        assert_eq!(faces.len(), self.faces());
        let list: Vec<String> = order
            .iter()
            .map(|&i| format!("#{}", w.face(&faces[i])))
            .collect();
        let shell = w.add(format!("CLOSED_SHELL('',({}))", list.join(",")));
        let solid = w.add(format!("MANIFOLD_SOLID_BREP('tube',#{shell})"));
        let units = [
            "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))",
            "(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))",
            "(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())",
        ]
        .map(|u| w.add(u.into()));
        let [mm, rad, sr] = units;
        let near = w.add(format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-06),#{mm},'','')"
        ));
        let context = w.add(format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{near}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        w.add(format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
        ));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 1 1 1 1 }}'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            w.0.concat()
        )
    }
}

/// What the file `text` comes to where it is not `tube` whole: one solid with its faces, volume
/// and area and nothing found, and with `full` nothing a full check finds.
fn fault(tube: &Tube<'_>, text: &str, full: bool) -> Option<String> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let exchange = parse(text).unwrap().exchange;
    let read = match import(&exchange, &ReadOptions::default(), &mut cx) {
        Ok(read) => read,
        Err(e) => return Some(format!("{e:?}")),
    };
    let ([b], []) = (read.built.as_slice(), read.unbuilt.as_slice()) else {
        return Some(format!("{} built, {:?}", read.built.len(), read.unbuilt));
    };
    if b.kind != SolidOrSheet::Solid || !b.findings.list.is_empty() {
        return Some(format!("{:?} {:?}", b.kind, b.findings.list));
    }
    let spec =
        MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
    let m = mass(
        &b.body,
        &spec,
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let [volume, area] = tube.volume_and_area();
    let near = |a: f64, b: f64| (a - b).abs() < 1e-8 * b;
    let faces = b.body.faces().count();
    if faces != tube.faces() || !near(m.volume, volume) || !near(m.area, area) {
        return Some(format!(
            "{faces} faces, volume {} not {volume}, area {} not {area}, {:?}",
            m.volume, m.area, b.notes
        ));
    }
    if full {
        let r = scx_check::check(&b.body, &mut cx, Scope::Full).unwrap();
        if !r.is_clean() || r.class != Class::Solid {
            return Some(format!("{r:?}"));
        }
    }
    None
}

/// The faces of `tube` as written, the other way, and with every third one after another.
fn orders(tube: &Tube<'_>) -> [Vec<usize>; 3] {
    let n = tube.faces();
    let mixed = (0..3).flat_map(|k| (k..n).step_by(3)).collect();
    [(0..n).collect(), (0..n).rev().collect(), mixed]
}

/// Every set of `against` faces of `tube`, in every order of [`orders`], from both `seams`.
fn all(tube: Tube<'_>, seams: &[f64], failed: &mut Vec<String>) {
    for against in 0..1_u32 << tube.inner() {
        for &seam in seams {
            let tube = Tube {
                against,
                seam,
                ..tube
            };
            for (k, order) in orders(&tube).iter().enumerate() {
                if let Some(why) = fault(&tube, &tube.step(order), against == 0 && k == 0) {
                    let (n, cuts) = (tube.bends.len(), tube.cuts);
                    failed.push(format!(
                        "{n} bends, {cuts} faces round, against {against:b}, seam {seam:.3}, order {k}: {why}"
                    ));
                }
            }
        }
    }
}

const ROD: Tube<'_> = Tube {
    walls: &[8.0],
    bends: &[FRAC_PI_2, FRAC_PI_2],
    cuts: 1,
    seam: 0.0,
    against: 0,
    ring: false,
};

/// The pin's tube of radii 8 and 5 bent through two quarter circles, each wall of each bend one
/// face with its seam, whichever loops of the inner wall are the wrong way round. It read one
/// such as the rest of its torus: a closed solid of 2.3 times the volume.
#[test]
fn a_tube_bent_through_two_torus_faces_imports_whole_whichever_loop_disagrees() {
    let tube = Tube {
        walls: &[8.0, 5.0],
        ..ROD
    };
    let mut failed = Vec::new();
    all(tube, &[0.0, FRAC_PI_2, PI], &mut failed);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's rods of radius 8 bent through three, four and five bends, whichever loops are the
/// wrong way round. With all of three so, it read the middle one, which has only bends beside it,
/// as the rest of its torus.
#[test]
fn a_rod_bent_through_three_to_five_torus_faces_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for degrees in [
        &[30.0_f64, 90.0, 30.0][..],
        &[30.0, 40.0, 50.0, 30.0],
        &[30.0; 5],
    ] {
        let bends: Vec<f64> = degrees.iter().map(|d| d.to_radians()).collect();
        let rod = Tube {
            bends: &bends,
            ..ROD
        };
        all(rod, &[0.0, FRAC_PI_2], &mut failed);
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The same tube and rods with each bend's wall in two halves side by side, so that no face has
/// a seam and each one's loop bounds a patch of its torus or all the rest of it.
#[test]
fn a_tube_bent_through_half_tube_faces_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    let tube = Tube {
        walls: &[8.0, 5.0],
        cuts: 2,
        ..ROD
    };
    all(tube, &[0.0, 0.5], &mut failed);
    let bends = [30.0_f64, 90.0, 30.0].map(f64::to_radians);
    let rod = Tube {
        bends: &bends,
        cuts: 2,
        ..ROD
    };
    all(rod, &[0.0, 0.5], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

/// A ring in patches with no other face beside them, whichever are the wrong way round. All of them
/// so, each confirms the next, and each read as the rest of the torus gives seven times the ring's
/// volume (the pin's answer, `bug:step-ring-in-patches-all-reversed-seven-fold`).
#[test]
fn a_ring_in_patches_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    let bends = [FRAC_PI_2; 4];
    let ring = Tube {
        bends: &bends,
        cuts: 2,
        ring: true,
        ..ROD
    };
    all(ring, &[0.5], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}
