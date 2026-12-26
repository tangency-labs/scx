// Written for solidcorex. Apache-2.0.
//! Bars turned about the z axis from cylinders, cones and spheres, some with their loops written
//! the wrong way round, read whole whichever they are and in whatever order the file lists them.
//! Every volume and area is a closed form.

use super::*;

/// What a span between two heights of a bar is turned from.
#[derive(Clone, Copy, Debug)]
enum Span {
    Cylinder,
    Cone,
    /// A sphere centred on the axis at this height.
    Ball(f64),
}

/// How the faces go round a span.
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// One face, with a seam edge along it.
    Seam,
    /// Two faces side by side.
    Halves,
    /// One face with a seam edge along it, but a last span to a point bounded by its rim alone.
    Cap,
}

/// A wall from the bottom of the bar to its top: the height and the radius at the ends of its
/// spans. The last radius may be 0, a point.
#[derive(Clone, Copy, Debug)]
struct Wall<'a> {
    at: &'a [[f64; 2]],
    spans: &'a [Span],
}

#[derive(Clone, Copy, Debug)]
struct Bar<'a> {
    /// The outer wall, and the wall of a bore right through.
    walls: &'a [Wall<'a>],
    cut: Cut,
    /// Whether the spheres' own axes lean, not along the bar.
    lean: bool,
    /// Which faces of the last wall, from the bottom and round it, have their loops the way round
    /// that disagrees with their `same_sense`.
    against: u32,
}

impl Wall<'_> {
    fn ends(&self) -> impl Iterator<Item = (Span, [[f64; 2]; 2])> {
        let pairs = self.at.windows(2).map(|w| [w[0], w[1]]);
        self.spans.iter().copied().zip(pairs)
    }

    /// The volume inside it and its area.
    fn volume_and_area(&self) -> [f64; 2] {
        let mut sum = [0.0; 2];
        for (span, [[z, r], [top, s]]) in self.ends() {
            let h = top - z;
            let [volume, area] = match span {
                Span::Cylinder => [PI * r * r * h, TAU * r * h],
                Span::Cone => [
                    PI * h * (r * r + r * s + s * s) / 3.0,
                    PI * (r + s) * (h * h + (r - s) * (r - s)).sqrt(),
                ],
                Span::Ball(c) => {
                    let (a, b) = (z - c, top - c);
                    let square = r * r + a * a;
                    let cubes = (b * b * b - a * a * a) / 3.0;
                    [PI * (square * h - cubes), TAU * square.sqrt() * h]
                }
            };
            sum[0] += volume;
            sum[1] += area;
        }
        sum
    }
}

impl Bar<'_> {
    fn round(&self) -> usize {
        if matches!(self.cut, Cut::Halves) {
            2
        } else {
            1
        }
    }

    /// The faces of the last wall.
    fn turnable(&self) -> usize {
        self.walls.last().unwrap().spans.len() * self.round()
    }

    fn surface(&self, w: &mut Lines, span: Span, [[z, r], [top, s]]: [[f64; 2]; 2]) -> usize {
        let x = [1.0, 0.0, 0.0];
        match span {
            Span::Cylinder => {
                let f = w.frame([0.0, 0.0, z], [0.0, 0.0, 1.0], x);
                w.add(format!("CYLINDRICAL_SURFACE('',#{f},{r:.16})"))
            }
            Span::Cone => {
                // The axis runs the way the cone widens, from its wide end.
                let (at, wide, up) = if s > r { (top, s, 1.0) } else { (z, r, -1.0) };
                let f = w.frame([0.0, 0.0, at], [0.0, 0.0, up], x);
                let angle = fmath::atan2((s - r).abs(), top - z);
                w.add(format!("CONICAL_SURFACE('',#{f},{wide:.16},{angle:.16})"))
            }
            Span::Ball(c) => {
                let (axis, x) = if self.lean {
                    ([0.48, 0.6, 0.64], [0.6, -0.48, 0.0])
                } else {
                    ([0.0, 0.0, 1.0], x)
                };
                let f = w.frame([0.0, 0.0, c], axis, x);
                let radius = (r * r + (z - c) * (z - c)).sqrt();
                w.add(format!("SPHERICAL_SURFACE('',#{f},{radius:.16})"))
            }
        }
    }

    fn step(&self, order: &[usize]) -> File {
        let mut w = Lines::default();
        let n = self.round();
        let radial = |i: usize| {
            let a = 0.3 + TAU * i as f64 / n as f64;
            [fmath::cos(a), fmath::sin(a), 0.0]
        };
        let up = [0.0, 0.0, 1.0];
        let (mut faces, mut wrongs): (Vec<Face>, _) = (Vec::new(), BTreeSet::new());
        let (mut volume, mut area) = (0.0, 0.0);
        let mut flats: [Vec<Vec<(usize, bool)>>; 2] = [Vec::new(), Vec::new()];
        for (wi, wall) in self.walls.iter().enumerate() {
            let outer = wi == 0;
            // At each height the corners, and the arcs between them the way the angle grows; at a
            // point one corner and no arc.
            let mut corners = Vec::new();
            let mut arcs = Vec::new();
            for &[z, r] in wall.at {
                let points = if r > 0.0 { n } else { 1 };
                let at: Vec<usize> = (0..points)
                    .map(|i| {
                        let p = w.point(off([0.0, 0.0, z], radial(i), r));
                        w.add(format!("VERTEX_POINT('',#{p})"))
                    })
                    .collect();
                let ring: Vec<usize> = (0..if r > 0.0 { n } else { 0 })
                    .map(|i| {
                        let f = w.frame([0.0, 0.0, z], up, radial(0));
                        w.circle(f, r, [at[i], at[(i + 1) % n]])
                    })
                    .collect();
                corners.push(at);
                arcs.push(ring);
            }
            for (k, (span, ends)) in wall.ends().enumerate() {
                let bare = match self.cut {
                    Cut::Seam | Cut::Halves => false,
                    Cut::Cap => arcs[k + 1].is_empty(),
                };
                let along: Vec<usize> = if bare {
                    Vec::new()
                } else {
                    (0..n)
                        .map(|i| {
                            let [low, high] = [k, k + 1].map(|k| corners[k][i % corners[k].len()]);
                            self.meridian(&mut w, span, ends, radial(i), [low, high])
                        })
                        .collect()
                };
                for i in 0..n {
                    let surface = self.surface(&mut w, span, ends);
                    // Counter-clockwise about the normal away from the axis.
                    let low = (arcs[k][i], true);
                    let high = arcs[k + 1].get(i).map(|&e| (e, false));
                    let mut bounds = if along.is_empty() {
                        let mut both = vec![vec![low]];
                        both.extend(high.map(|h| vec![h]));
                        both
                    } else {
                        let mut one = vec![low, (along[(i + 1) % n], true)];
                        one.extend(high);
                        one.push((along[i], false));
                        vec![one]
                    };
                    let wrong = wi + 1 == self.walls.len() && self.against >> (k * n + i) & 1 == 1;
                    if outer == wrong {
                        bounds.iter_mut().for_each(|b| turned(b));
                    }
                    if wrong {
                        wrongs.insert(faces.len());
                    }
                    let bounds = bounds.into_iter().map(|b| ("FACE_BOUND", b)).collect();
                    faces.push((bounds, surface, outer));
                }
            }
            // The arcs run counter-clockwise about +z: clockwise about the bottom's normal.
            for (top, ring) in [(false, arcs.first()), (true, arcs.last())] {
                let mut uses: Vec<_> = ring.unwrap().iter().map(|&e| (e, true)).collect();
                if uses.is_empty() {
                    continue;
                }
                if outer != top {
                    turned(&mut uses);
                }
                flats[usize::from(top)].push(uses);
            }
            let sign = if outer { 1.0 } else { -1.0 };
            let [v, a] = wall.volume_and_area();
            volume += sign * v;
            area += a;
            let [low, high] = [wall.at.first(), wall.at.last()].map(|e| e.unwrap()[1]);
            area += sign * PI * (low * low + high * high);
        }
        let (bottom, top) = (self.walls[0].at[0][0], self.walls[0].at.last().unwrap()[0]);
        for (rings, z, way) in [(&flats[0], bottom, -1.0), (&flats[1], top, 1.0)] {
            if rings.is_empty() {
                continue;
            }
            let f = w.frame([0.0, 0.0, z], [0.0, 0.0, way], [1.0, 0.0, 0.0]);
            let plane = w.add(format!("PLANE('',#{f})"));
            let kinds = ["FACE_OUTER_BOUND", "FACE_BOUND"];
            faces.push((kinds.into_iter().zip(rings.clone()).collect(), plane, true));
        }
        let order: Vec<usize> = order.iter().copied().filter(|&i| i < faces.len()).collect();
        w.solid(&faces, &order, &wrongs, volume, area)
    }

    /// The edge up a span in the half plane towards `out`.
    fn meridian(
        &self,
        w: &mut Lines,
        span: Span,
        [[z, r], [top, s]]: [[f64; 2]; 2],
        out: V,
        ends: [usize; 2],
    ) -> usize {
        let Span::Ball(c) = span else {
            let p = w.point(off([0.0, 0.0, z], out, r));
            let d = off([0.0, 0.0, top - z], out, s - r);
            let d = w.add(format!(
                "DIRECTION('',({:.16},{:.16},{:.16}))",
                d[0], d[1], d[2]
            ));
            let v = w.add(format!("VECTOR('',#{d},1.)"));
            let l = w.add(format!("LINE('',#{p},#{v})"));
            return w.add(format!("EDGE_CURVE('',#{},#{},#{l},.T.)", ends[0], ends[1]));
        };
        let f = w.frame([0.0, 0.0, c], [out[1], -out[0], 0.0], out);
        w.circle(f, (r * r + (z - c) * (z - c)).sqrt(), ends)
    }
}

/// Every set of `against` faces of `bar`, however its faces go round it, the
/// orders of [`orders`] in turn, or all of them where the sets are few.
fn every(walls: &[Wall<'_>], cuts: &[Cut], leans: &[bool], failed: &mut Vec<String>) {
    for &cut in cuts {
        for &lean in leans {
            let bar = Bar {
                walls,
                cut,
                lean,
                against: 0,
            };
            for against in 0..1_u32 << bar.turnable() {
                let bar = Bar { against, ..bar };
                let n = walls
                    .iter()
                    .map(|w| w.spans.len() * bar.round())
                    .sum::<usize>()
                    + 2;
                let few = bar.turnable() < 4;
                for (k, order) in orders(n).iter().enumerate() {
                    if !few && k != against as usize % 3 {
                        continue;
                    }
                    if let Some(why) = fault(&bar.step(order), against == 0 && k == 0, k == 0) {
                        failed.push(format!(
                            "{:?}, {cut:?}, lean {lean}, against {against:b}, order {k}: {why}",
                            walls[walls.len() - 1]
                        ));
                    }
                }
            }
        }
    }
}

const CUTS: [Cut; 2] = [Cut::Seam, Cut::Halves];

const DOMES: [Cut; 3] = [Cut::Seam, Cut::Halves, Cut::Cap];

const CYLINDERS: Wall<'_> = Wall {
    at: &[[0.0, 5.0], [4.0, 5.0], [9.0, 5.0], [11.0, 5.0]],
    spans: &[Span::Cylinder; 3],
};

const CONES: Wall<'_> = Wall {
    at: &[[0.0, 6.0], [4.0, 5.0], [6.0, 4.5], [11.0, 7.0]],
    spans: &[Span::Cone; 3],
};

/// Zones of the ball of radius 10 about the origin.
const ZONES: Wall<'_> = Wall {
    at: &[[-8.0, 6.0], [-6.0, 8.0], [0.0, 10.0], [6.0, 8.0]],
    spans: &[Span::Ball(0.0); 3],
};

/// A cylinder, a cone, a zone of a ball of radius 10 and a cylinder.
const MIXED: Wall<'_> = Wall {
    at: &[[0.0, 5.0], [4.0, 5.0], [8.0, 8.0], [10.0, 6.0], [13.0, 6.0]],
    spans: &[Span::Cylinder, Span::Cone, Span::Ball(2.0), Span::Cylinder],
};

#[test]
fn a_bar_of_cylinders_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    every(&[CYLINDERS], &CUTS, &[false], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

#[test]
fn a_bar_of_cones_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    every(&[CONES], &CUTS, &[false], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

#[test]
fn a_bar_of_ball_zones_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    every(&[ZONES], &CUTS, &[false], &mut failed);
    every(&[ZONES], &[Cut::Halves], &[true], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

#[test]
fn a_bar_of_a_cylinder_a_cone_and_a_ball_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    every(&[MIXED], &CUTS, &[false], &mut failed);
    every(&[MIXED], &[Cut::Halves], &[true], &mut failed);
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

/// One face on each kind beside flats alone, and a bore of each kind, whose faces look inwards.
#[test]
fn a_bar_or_a_bore_of_one_span_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    let outer = Wall {
        at: &[[0.0, 9.0], [6.0, 9.0]],
        spans: &[Span::Cylinder],
    };
    for (at, span) in [
        ([[0.0, 5.0], [6.0, 5.0]], Span::Cylinder),
        ([[0.0, 3.0], [6.0, 5.0]], Span::Cone),
        ([[0.0, 8.0], [6.0, 8.0]], Span::Ball(3.0)),
    ] {
        let wall = Wall {
            at: &at,
            spans: &[span],
        };
        every(&[wall], &CUTS, &[false], &mut failed);
        every(&[outer, wall], &CUTS, &[false], &mut failed);
        if matches!(span, Span::Ball(_)) {
            every(&[wall], &[Cut::Halves], &[true], &mut failed);
            every(&[outer, wall], &[Cut::Halves], &[true], &mut failed);
        }
    }
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}

/// A cylinder that ends in a cone's point, or in less than half a ball, half of one or more, whose
/// face holds the pole; and each on a flat alone.
#[test]
fn a_bar_that_ends_in_a_point_or_a_dome_imports_whole_whichever_loops_disagree() {
    let mut failed = Vec::new();
    for (top, span) in [
        (14.0, Span::Cone),
        (10.0, Span::Ball(0.0)),
        (14.0, Span::Ball(8.0)),
        (26.0, Span::Ball(16.0)),
    ] {
        let rod = Wall {
            at: &[[0.0, 6.0], [8.0, 6.0], [top, 0.0]],
            spans: &[Span::Cylinder, span],
        };
        let end = Wall {
            at: &rod.at[1..],
            spans: &[span],
        };
        let leans = [false, true];
        for wall in [rod, end] {
            every(&[wall], &DOMES, &leans[..1], &mut failed);
            if matches!(span, Span::Ball(_)) {
                every(&[wall], &DOMES[2..], &leans[1..], &mut failed);
            }
        }
    }
    assert!(failed.is_empty(), "{} {failed:#?}", failed.len());
}
