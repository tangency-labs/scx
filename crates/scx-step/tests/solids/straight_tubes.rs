// Written for solidcorex. Apache-2.0.
//! Straight tubes and bars, their walls splines and not cylinders or cones (#3629). A wall is an exact
//! rational circle times a spline along the tube, whose rows are all on its line and not evenly
//! spaced. The seam is a spline too, so that how far round the wall it is, is known to its rounding
//! only. It runs along a line of the wall, and on such a one no cell of the volume's enclosure under it
//! came out as nothing.

use std::f64::consts::{PI, TAU};

use scx_num::fmath;

use super::*;

/// The rows of a wall, as parts of its length, and the knots along it with how often each is there.
#[derive(Clone, Copy, Debug)]
struct Rows {
    degree: usize,
    at: &'static [f64],
    knots: &'static [(f64, usize)],
}

/// The tube of the issue.
const CUBIC: Rows = Rows {
    degree: 3,
    at: &[0.0, 0.1, 0.35, 0.75, 1.0],
    knots: &[(2.0, 4), (4.0, 1), (6.0, 4)],
};

const QUADRATIC: Rows = Rows {
    degree: 2,
    at: &[0.0, 0.2, 1.0],
    knots: &[(0.0, 3), (1.0, 3)],
};

/// A tube along z of its place, `long`, its wall's radius going from one to the other.
#[derive(Clone, Copy, Debug)]
struct Tube {
    place: Place,
    long: f64,
    outer: [f64; 2],
    inner: Option<[f64; 2]>,
    /// How far round from x the seams are.
    seam: f64,
    rows: Rows,
}

/// Records numbered from 400.
struct Records {
    text: String,
    next: u64,
}

impl Records {
    fn add(&mut self, record: &str) -> String {
        let id = self.next;
        self.next += 1;
        writeln!(self.text, "#{id}={record};").unwrap();
        format!("#{id}")
    }

    fn point(&mut self, p: [f64; 3]) -> String {
        self.add(&format!("CARTESIAN_POINT('',{})", list(p)))
    }

    fn direction(&mut self, d: [f64; 3]) -> String {
        self.add(&format!("DIRECTION('',{})", list(d)))
    }

    /// An edge from `a` to `b`, and that edge run `forward` or back.
    fn edge(&mut self, [a, b]: [&str; 2], curve: &str) -> [String; 2] {
        let edge = self.add(&format!("EDGE_CURVE('',{a},{b},{curve},.T.)"));
        ["T", "F"].map(|way| self.add(&format!("ORIENTED_EDGE('',*,*,{edge},.{way}.)")))
    }

    fn bound(&mut self, kind: &str, uses: &[&str]) -> String {
        let of = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        self.add(&format!("{kind}('',{of},.T.)"))
    }
}

fn knots(of: &[(f64, usize)]) -> String {
    let times: Vec<String> = of.iter().map(|(_, m)| m.to_string()).collect();
    let at: Vec<String> = of.iter().map(|(t, _)| format!("{t:?}")).collect();
    format!("({}),({})", times.join(","), at.join(","))
}

impl Tube {
    /// The point `r` from the axis, `angle` round from the seam, a part `s` of the way up.
    fn at(&self, r: f64, angle: f64, s: f64) -> [f64; 3] {
        let (sin, cos) = fmath::sin_cos(self.seam + angle);
        self.place.point([r * cos, r * sin, s * self.long])
    }

    /// One wall, with its edges at the bottom and at the top, each both ways.
    fn wall(&self, of: &mut Records, [r0, r1]: [f64; 2], out: bool) -> (String, [[String; 2]; 2]) {
        let radius = |s: f64| r0 + (r1 - r0) * s;
        let diagonal = 0.5_f64.sqrt();
        let mut net = Vec::new();
        let mut weights = Vec::new();
        for k in 0..9_u32 {
            let odd = k % 2 == 1;
            let (far, w) = if odd {
                (1.0 / diagonal, diagonal)
            } else {
                (1.0, 1.0)
            };
            // The last column is the first one, to the bit.
            let angle = f64::from(k % 8) * TAU / 8.0;
            let row = |s: &f64| of.point(self.at(radius(*s) * far, angle, *s));
            let row: Vec<String> = self.rows.at.iter().map(row).collect();
            net.push(format!("({})", row.join(",")));
            weights.push(format!("({})", vec![format!("{w:?}"); row.len()].join(",")));
        }
        let (degree, along) = (self.rows.degree, knots(self.rows.knots));
        let (times, at) = along.split_once("),(").unwrap();
        let surface = of.add(&format!(
            "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,{degree},({}),.UNSPECIFIED.,.F.,.F.,.F.)\
             B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),{times}),(0.,0.25,0.5,0.75,1.),({at},.UNSPECIFIED.)\
             GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
             REPRESENTATION_ITEM('')SURFACE())",
            net.join(","),
            weights.join(","),
        ));
        let line: Vec<String> = self
            .rows
            .at
            .iter()
            .map(|&s| of.point(self.at(radius(s), 0.0, s)))
            .collect();
        let seam = of.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),.UNSPECIFIED.,.F.,.F.,{along},.UNSPECIFIED.)",
            line.join(","),
        ));
        let (axis, zero) = (
            self.place.direction([0.0, 0.0, 1.0]),
            self.at(0.0, 0.0, 0.0),
        );
        let first = self.at(1.0, 0.0, 0.0);
        let first = [0, 1, 2].map(|k| first[k] - zero[k]);
        let ends = [(0.0, r0), (1.0, r1)].map(|(s, r)| {
            let vertex = of.point(self.at(r, 0.0, s));
            let vertex = of.add(&format!("VERTEX_POINT('',{vertex})"));
            let (at, z, x) = (
                of.point(self.at(0.0, 0.0, s)),
                of.direction(axis),
                of.direction(first),
            );
            let frame = of.add(&format!("AXIS2_PLACEMENT_3D('',{at},{z},{x})"));
            let circle = of.add(&format!("CIRCLE('',{frame},{r:?})"));
            let edge = of.edge([&vertex, &vertex], &circle);
            (vertex, edge)
        });
        let [(low, bottom), (high, top)] = ends;
        let [up, down] = of.edge([&low, &high], &seam);
        // Round it from outside; the face of a hole is the same one turned over.
        let mut round = vec![&bottom[0], &up, &top[1], &down];
        if !out {
            round = vec![&up, &top[0], &down, &bottom[1]];
        }
        let round: Vec<&str> = round.into_iter().map(String::as_str).collect();
        let bound = of.bound("FACE_OUTER_BOUND", &round);
        let sense = if out { "T" } else { "F" };
        let face = of.add(&format!("ADVANCED_FACE('',({bound}),{surface},.{sense}.)"));
        (face, [bottom, top])
    }

    fn text(&self) -> String {
        let mut of = Records {
            text: String::new(),
            next: 400,
        };
        let (wall, outer) = self.wall(&mut of, self.outer, true);
        let hole = self.inner.map(|r| self.wall(&mut of, r, false));
        let mut faces = vec![wall];
        for (end, up) in [(0, false), (1, true)] {
            // Left about the way out: the top's circle runs on, the bottom's back.
            let way = usize::from(!up);
            let mut bounds = vec![of.bound("FACE_OUTER_BOUND", &[&outer[end][way]])];
            if let Some((_, inner)) = &hole {
                bounds.push(of.bound("FACE_BOUND", &[&inner[end][1 - way]]));
            }
            let z = self
                .place
                .direction([0.0, 0.0, if up { 1.0 } else { -1.0 }]);
            let (at, zero) = (self.at(0.0, 0.0, end as f64), self.at(1.0, 0.0, end as f64));
            let x = [0, 1, 2].map(|k| zero[k] - at[k]);
            let (at, z, x) = (of.point(at), of.direction(z), of.direction(x));
            let frame = of.add(&format!("AXIS2_PLACEMENT_3D('',{at},{z},{x})"));
            let plane = of.add(&format!("PLANE('',{frame})"));
            faces.push(of.add(&format!(
                "ADVANCED_FACE('',({}),{plane},.T.)",
                bounds.join(",")
            )));
        }
        faces.extend(hole.map(|h| h.0));
        let shell = of.add(&format!("CLOSED_SHELL('',({}))", faces.join(",")));
        let records = format!("{}#40=MANIFOLD_SOLID_BREP('{NAME}',{shell});", of.text);
        part(Unit::Mm, "#40", &records)
    }

    /// `π h (a² + ab + b²) / 3` for each wall.
    fn volume(&self) -> f64 {
        let cone = |[a, b]: [f64; 2]| PI * self.long * (a * a + a * b + b * b) / 3.0;
        cone(self.outer) - self.inner.map_or(0.0, cone)
    }

    /// Reads it: one sound solid of its volume.
    fn holds(&self) {
        let got = read(&self.text());
        assert!(got.unbuilt.is_empty(), "{self:?}: {:?}", got.unbuilt);
        let [b] = got.built.as_slice() else {
            panic!("{self:?}: {} bodies", got.built.len())
        };
        assert_eq!(b.findings.class, scx_check::Class::Solid, "{self:?}");
        assert!(b.findings.list.is_empty(), "{self:?}: {:?}", b.findings);
        assert_eq!(
            b.body.faces().len(),
            if self.inner.is_some() { 4 } else { 3 }
        );
        let (volume, want) = (measure(&b.body).volume, self.volume());
        assert!(
            (volume - want).abs() <= 1e-9 * want,
            "{self:?}: {volume} for {want}"
        );
    }
}

/// The two tubes of the issue: along (12, 5, 0) with the seam up, and the same moved and turned.
const PLACES: [Place; 2] = [
    Place {
        at: [0.0; 3],
        z: [12.0, 5.0, 0.0],
        x: [0.0, 0.0, 1.0],
    },
    Place {
        at: [7.0, -3.0, 11.0],
        z: [14.0, 22.0, -29.0],
        x: [1.0, 2.0, 2.0],
    },
];

#[test]
fn a_straight_tube_of_splines_is_read() {
    for place in PLACES {
        for (rows, inner) in [(CUBIC, 1.0), (QUADRATIC, 0.5)] {
            let tube = Tube {
                place,
                long: 13.0,
                outer: [2.0; 2],
                inner: Some([inner; 2]),
                seam: 0.0,
                rows,
            };
            tube.holds();
            Tube {
                inner: None,
                ..tube
            }
            .holds();
        }
    }
}
/// Wherever the tube lies and its seam is, a bar and a cone as well: whether one was read hung on how
/// its axis leans and on how the rounding fell.
#[test]
fn wherever_it_lies_and_its_seam_is() {
    let far = Place {
        at: [100.0, 50.0, -20.0],
        z: [1.0, 1.0, 1.0],
        x: [1.0, -1.0, 0.0],
    };
    for place in [PLACES[0], PLACES[1], PLAIN, TURNED, far] {
        for (rows, outer, inner) in [
            (CUBIC, [2.0; 2], None),
            (CUBIC, [2.0; 2], Some([1.95; 2])),
            (QUADRATIC, [2.0; 2], Some([1.999; 2])),
            (CUBIC, [2.0, 3.0], None),
            (QUADRATIC, [2.0, 3.0], Some([1.0, 2.0])),
        ] {
            for turn in 0..8 {
                Tube {
                    place,
                    long: 13.0,
                    outer,
                    inner,
                    seam: f64::from(turn) * TAU / 16.0,
                    rows,
                }
                .holds();
            }
        }
    }
}
