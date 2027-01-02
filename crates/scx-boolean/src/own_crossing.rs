// Written for solidcorex. Apache-2.0.
//! The cylinder seams that stand near another cylinder's wall without touching it (PF6253).
//!
//! Two parallel cylinders sunk a hair into each other cross in two lines, and between those
//! lines each wall is as near the other as the lens is deep: two rods of radius 5 sunk 1e-5
//! cross 1.4e-2 apart with the walls nowhere past 1e-5. A chart seam of one wall there is
//! within the resolution of the other wall all along, and was read as an edge lying on it, a
//! third contact between the two crossings, though turning the cylinder about its own axis
//! moves it anywhere else and changes nothing of the solid.
//!
//! A seam, or a line that parts one cylinder into two faces, is no place of the shape: the wall
//! is smooth across it. It meets another wall only where the two walls meet, and that is their
//! section. The same goes for the walls' rims at one level: two circles cross where the walls
//! do and run along each other nowhere, however near they stand between. The seam still bounds
//! its own wall's face; what it does not do is meet the other wall.
//!
//! [`OwnCrossings`] holds the pairs of walls that cross in two lines, and the seams of each near the
//! other and farther than the merge's reach from both lines. It is decided once, before any
//! contact is made, and read by stage 2 (no contact), stage 3 (so no merged point) and stage 4
//! (no piece running along the other wall's rim), each for that seam or rim against that wall
//! alone.
//!
//! Only a pair whose answer is two lines over the whole height both walls share is decided:
//! axes parallel to rounding, each wall's faces whole from one end of it to the other, and the section
//! builder's own closed form giving two transversal lines and nothing else. A touch, a
//! band (PF670), a coincident or leaning pair, a wall whose chamfer or round starts within the reach
//! of the other's end but not at it, a line a trim cuts short, or a pair with a seam
//! within the reach of one of its lines, is read as before.
//!
//! Two walls whose axes lean meet in no lines, but a seam is no more a place of the shape there
//! (PF7793, PF7794): rods on nearly one axis leave crescents outside each other that open to
//! their ends, and a seam in one shallower than the resolution was read as lying on the other
//! wall to its end, though the crescent is deeper beside it. Where each wall stands out of the
//! other by more than the reach at some height both share, so that neither lies on the other, a
//! seam meets the other wall where its line crosses that cylinder ([`OwnCrossings::pierced`]), once
//! or twice, and its ends are apart from the wall unless the section passes within the reach of one
//! ([`Leaning`]).
//!
//! Two crossing rods whose axes pass each other a hair apart (PF9121), at any angle, stand that hair
//! from each other where the axes' common normal meets the walls, and the section passes there in two
//! branches: `sqrt(8 r d)` apart for equal radii `r` and a distance `d`, 6e-3 for a radius of 2 and
//! 2.5e-6. A seam there was read as lying on the other wall between them, and the loops wound. It
//! crosses the wall at each branch, or none of them where it is on the outer side.
//!
//! A chamfer past a wall's end is nearer the other wall's rim than the wall is (PF6645): a point
//! `d` inside a rod is `d / sqrt 2` from its 45 degree chamfer, so rods sunk 1.2e-5 have walls that
//! cross and a rim that read as touching the chamfer once. Where the other wall ends flat at the
//! chamfer's level, the chamfer is all on the other side of that level, and meets the wall only
//! where the two rims meet: on the lines. The rim and the chamfer are apart, and so are the
//! chamfer's own edges and corners and the wall, as a seam is.
//!
//! Where the other wall runs on past the rim (PF7021), the lens goes on between the chamfer and that
//! wall. It closes in one curve from the one line to the other, unless the wall ends before that or a
//! flare widens it: then two curves run on from the lines to that end. The chamfer's corner on the rim
//! is apart from the wall, off the lines as it is; the chamfer's own edges cross the wall on that curve,
//! or nowhere where the wall ends first. At a depth of exactly the resolution the two are as near as a
//! touch all over the lens, and are told to cross ([`OwnCrossings::close_the_lens`]).
//!
//! Where both walls end in a chamfer at one level (PF7022), the lens closes on the two chamfers. Their
//! curve runs past both rims from line to line, nearer a rim than the resolution where the lens is
//! thin, and a chamfer's edge that starts between the lines crosses it as near the rim's corner: the
//! merge makes the two one point, and the curve and the rim, each cut there, leave it along each other.
//! The curve is on the far side of the rim's level all the way ([`OwnCrossings::closes_past`]).
//! Two chamfers' edges may cross the curve at one place, each by its own corner, the corners farther
//! apart than the resolution or not: that place is one point on the curve
//! ([`OwnCrossings::meets_past_both`]).
//!
//! A wall may end at a slanted plane, its rim an ellipse (PF7777): the height it ends at is then that
//! plane's over the place asked ([`End`]), and the heights two walls share are read at each line. Read
//! at the rim's lowest and highest points, a slanted rim was no end at all, and at a depth of exactly the
//! resolution it and the seams in the lens were taken for touches of the other wall. A slanted end on
//! either wall beside a chamfer or a round on either is read as before.

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, Vertex, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Contact, Intersection, Necks, Rims};
use scx_surface::{
    Closed, Contact as HitContact, CurveSurfaceHit, Cylinder, Surface, SurfaceError,
};

use crate::contact::{On, size_of};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};

/// The pairs of walls decided to cross in two lines, and the seams and their end vertices apart
/// from walls of the other operand, each with those walls' faces (module docs).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct OwnCrossings {
    /// The pairs of walls asked.
    asked: Asked,
    /// Each pair of `asked` decided to cross in two lines.
    crossed: BTreeMap<usize, Crossed>,
    /// Each seam, and each end of one, with the pairs of `asked` whose other wall it is apart from.
    edges: BTreeMap<(Side, EdgeId), Vec<usize>>,
    vertices: BTreeMap<(Side, VertexId), Vec<usize>>,
    /// The edges held apart from the other side's face of a pair of faces, of `a` and of `b` ([`Self::hold`]).
    held: BTreeMap<[FaceId; 2], Vec<(Side, EdgeId)>>,
    /// Each such edge, and each end of one, with the face of the other side it is held apart from.
    held_edges: BTreeSet<(Side, EdgeId, FaceId)>,
    held_ends: BTreeSet<(Side, VertexId, FaceId)>,
    /// A wall's rim, with the faces past the other wall's rim at its level ([`Past`]).
    rims: BTreeMap<(Side, EdgeId), Vec<FaceId>>,
    /// A corner on such a rim, off the lines, with the same faces; and one where a net ring's seams
    /// meet, with the planes it is apart from ([`Self::part`]).
    tips: BTreeMap<(Side, VertexId), Vec<FaceId>>,
    /// A whole end of `a`'s wall and one of `b`'s ([`whole_ends`]), of a pair in `crossed`.
    ends: BTreeSet<(FaceId, FaceId)>,
    /// A face past a wall's rim and what closes the lens with it: the other wall where that runs on
    /// past the rim, or a face past its own rim at the same level.
    closing: BTreeSet<(FaceId, FaceId)>,
    /// Where each edge that leaves such a rim crosses the other wall ([`Leaving`]).
    leaving: BTreeMap<(Side, EdgeId), Vec<Leaving>>,
    /// A seam of a wall that leans to the other, by the pair of `asked`: the parameters its line
    /// crosses the other wall's cylinder at, inside the edge.
    pierced: BTreeMap<(Side, EdgeId), Vec<Crossings>>,
    /// A rim of such a wall that stands out of the other wall, with the pairs of `asked`.
    crossing_rims: BTreeMap<(Side, EdgeId), Vec<usize>>,
    /// The faces of `a` and `b` on walls that all but meet in two nodes, with whether this operation is
    /// given their section as the nodes or as the branches of the stored walls (row PF9974).
    /// `None` for two cylinder faces that are none such, or whose section is not said.
    necks: BTreeMap<(FaceId, FaceId), Option<Necks>>,
    /// Of each face of a pair whose section `necks` says, its widest record ([`worst`]) and its straight seams: what
    /// [`Self::seam_past`] reads the other wall's seam against.
    walls: BTreeMap<(Side, FaceId), (Option<Accuracy>, Vec<EdgeId>)>,
}

/// Where an edge of a chamfer past a wall's rim crosses the other wall, which runs on past that rim.
#[derive(Debug, Clone, PartialEq)]
struct Leaving {
    /// The pieces of the rim at the other wall's end, on the side the edge leaves to, that bound the
    /// face it crosses: nothing here is said of that face's seams or of its other rim.
    rim: Vec<EdgeId>,
    /// The one place of the crossing: its own point, or the corner the edge starts at.
    at: Point3,
    /// Whether it is a place of its own though within reach of that corner: it is within reach of the
    /// other wall's end too, and the corner is not.
    own: bool,
    /// Whether the other wall's end is within reach of `at`: elsewhere the edge passes that end's rim
    /// off the wall, however near.
    end: bool,
}

/// A pair of walls, by its index in [`Asked`], and the parameters a seam crosses the other wall at.
type Crossings = (usize, Vec<f64>);

/// Two walls that cross in two lines.
#[derive(Debug, Clone, PartialEq)]
struct Crossed {
    lines: [Line; 2],
    /// `a`'s wall's axis: its origin, and its direction, a unit vector.
    axis: (Point3, Vec3),
    /// The ends of each wall, their heights along `axis`.
    ends: [[End; 2]; 2],
    /// How far from an end's plane a line's end is still at the wall's rim there: the operation's resolution
    /// and the rounding of copies, no record's accuracy. A record anywhere on either wall widens
    /// [`Walls::reach`], which finds what may meet; it says nothing of where this line ends.
    at_rim: f64,
    /// How thick their lens is at least, the rounding of copies taken off.
    thick: f64,
}

/// Where a wall ends: a plane across its axis, square to it or slanted, by its height along the
/// axis.
#[derive(Debug, Clone, Copy, PartialEq)]
struct End {
    /// The height at the axis's origin.
    level: f64,
    /// How the height rises from there across the axis: a vector square to it, zero for a plane square to the
    /// axis.
    lean: Vec3,
    /// The plane as stored: a point of it and its normal, for [`End::over`].
    plane: (Point3, Vec3),
    /// Whether the rim is an ellipse; a circle's end is read as square to the axis, to rounding.
    slanted: bool,
}

impl End {
    /// The plane through `at` of the unit normal `n`, over the axis through `o` along `z`; `None` where it
    /// holds the axis's direction, to `slack` over the length `size`.
    fn of(at: Point3, n: Vec3, (o, z): (Point3, Vec3), size: f64, slack: f64) -> Option<Self> {
        let up = n.dot(z);
        (up.abs() * size > slack).then(|| Self {
            level: n.dot(at - o) / up,
            lean: (z * up - n) / up,
            plane: (at, n),
            slanted: true,
        })
    }

    /// The end square to the axis through `o` along `z`, through `at`.
    fn level(at: Point3, (o, z): (Point3, Vec3)) -> Self {
        Self {
            level: (at - o).dot(z),
            lean: Vec3::new(0.0, 0.0, 0.0),
            plane: (at, z),
            slanted: false,
        }
    }

    /// The height over `p` along `z` from `o`, enclosed: every number as stored, the rounding of the
    /// sums and of the division in it however steep the plane stands.
    fn over(&self, (o, z): (Point3, Vec3), p: Point3) -> Ivl {
        let (at, n) = self.plane;
        let from = |q: Point3| q.map(Ivl::from) - p.map(Ivl::from);
        let (n, z) = (n.map(Ivl::from), z.map(Ivl::from));
        n.dot(from(at)) / n.dot(z) - z.dot(from(o))
    }

    /// The height over `p`, for heights from `o`.
    fn at(&self, o: Point3, p: Point3) -> f64 {
        self.level + self.lean.dot(p - o)
    }

    /// How much farther along the axis than square to the plane a point off it is: the secant of its slant.
    fn stretch(&self) -> f64 {
        fmath::hypot(self.lean.length(), 1.0)
    }

    /// Whether the two are one end of a wall of radius `r`, to `slack` square to them.
    fn is(&self, other: &Self, r: f64, slack: f64) -> bool {
        (self.level - other.level).abs() + (self.lean - other.lean).length() * r
            <= slack * self.stretch().max(other.stretch())
    }

    /// The end as heights along the axis through `o` along `z`, for one held along the axis through `from` along
    /// `along`, parallel to it either way.
    fn along(&self, (from, along): (Point3, Vec3), (o, z): (Point3, Vec3)) -> Self {
        let turn = along.dot(z);
        Self {
            level: (from + along * self.at(from, o) - o).dot(z),
            lean: self.lean * turn,
            ..*self
        }
    }
}

/// The heights two walls share over `p`, along the axis from `o`.
fn shared([[a0, a1], [b0, b1]]: &[[End; 2]; 2], o: Point3, p: Point3) -> [f64; 2] {
    [a0.at(o, p).max(b0.at(o, p)), a1.at(o, p).min(b1.at(o, p))]
}

/// How far from the plane through the two lines the walls `x` and `y` cross in either wall stands between them, at
/// most: across a lens each arc is about half its thickness from that plane, but across a crescent, one wall nearly inside the
/// other, many times it (radii 10 and 9 with 3e-5 between them at the widest: 2.7e-4 and 3e-4). `slack` is what the
/// axes' distance is read to. `None` where an arc is more than half its circle, and spreads past the lines.
fn bulge(x: &Cylinder, y: &Cylinder, slack: f64) -> Option<f64> {
    let (r, q) = (x.radius().mm(), y.radius().mm());
    let d = off(x, x.frame().origin(), y.frame().origin());
    // the plane's place from `x`'s axis towards `y`'s, and the walls' where they stand nearest
    let at = 0.5 * (d + (r - q) * (r + q) / d);
    let (sx, sy) = if r + q - d <= d - (r - q).abs() {
        (1.0, -1.0)
    } else if r >= q {
        (1.0, 1.0)
    } else {
        (-1.0, -1.0)
    };
    let far = (sx * r - at).abs().max((d + sy * q - at).abs());
    // `at` moves by up to half of `1 + |r^2 - q^2| / d^2` times the distance's error, and `d >= |r - q|`
    let read = slack * (2.0 + (r + q) / d);
    (at * sx >= 0.0 && (at - d) * sy >= 0.0 && far.is_finite() && read.is_finite())
        .then_some(far + read)
}

/// The largest [`End::stretch`] of either wall's ends: 1 where all are square to the axis.
fn steepest(ends: &[[End; 2]; 2]) -> f64 {
    ends.iter().flatten().map(End::stretch).fold(1.0, f64::max)
}

/// Pairs of walls, each wall by its faces: `a`'s, then `b`'s. A wall parted into many faces is
/// held once, not once for each face across it.
#[derive(Debug, Clone, Default, PartialEq)]
struct Asked {
    walls: Vec<[BTreeSet<FaceId>; 2]>,
    /// The pairs each face of `a`, and each of `b`, is of, by index into `walls`.
    of: [BTreeMap<FaceId, Vec<usize>>; 2],
}

impl Asked {
    /// Adds the pair of the walls of `faces`, and gives its index.
    fn add(&mut self, faces: &[Vec<Face<'_>>; 2]) -> usize {
        let i = self.walls.len();
        let walls = faces
            .each_ref()
            .map(|w| w.iter().map(|f| f.id()).collect::<BTreeSet<_>>());
        for (of, wall) in self.of.iter_mut().zip(&walls) {
            for &f in wall {
                of.entry(f).or_default().push(i);
            }
        }
        self.walls.push(walls);
        i
    }

    /// The pair the face `fa` of `a` and the face `fb` of `b` are of.
    fn find(&self, fa: FaceId, fb: FaceId) -> Option<usize> {
        let mut pairs = self.pairs(Side::A, fa).iter().copied();
        pairs.find(|&i| self.wall(i, Side::B).is_some_and(|w| w.contains(&fb)))
    }

    /// The pairs the face `f` of `side` is of.
    fn pairs(&self, side: Side, f: FaceId) -> &[usize] {
        let [a, b] = &self.of;
        let of = match side {
            Side::A => a,
            Side::B => b,
        };
        of.get(&f).map_or(&[], Vec::as_slice)
    }

    /// The faces of `side`'s wall of the pair `i`.
    fn wall(&self, i: usize, side: Side) -> Option<&BTreeSet<FaceId>> {
        let [a, b] = self.walls.get(i)?;
        Some(match side {
            Side::A => a,
            Side::B => b,
        })
    }
}

/// A rim of a wall where a chamfer or a round starts, and the faces of it there.
struct Past<'a> {
    rim: Edge<'a>,
    /// The rim's height along the first wall's axis from its origin.
    level: f64,
    faces: Vec<Face<'a>>,
}

/// What a wall's chamfer or round keeps apart from the other wall ([`Walls::beyond`]).
#[derive(Default)]
struct Beyond {
    /// A rim of one wall and a face past the other's rim at its level.
    rims: Vec<(Side, EdgeId, FaceId)>,
    /// The edges that leave a rim into the faces past it.
    edges: BTreeSet<(Side, EdgeId)>,
    /// The corners on such a rim.
    corners: BTreeSet<(Side, VertexId)>,
    /// A corner on a rim in `rims`, off the lines, and the face that rim is apart from.
    tips: Vec<(Side, VertexId, FaceId)>,
    /// A face of `side` past a rim, and the face of the other operand the lens closes on with it.
    closing: Vec<(Side, FaceId, FaceId)>,
    /// An edge that leaves such a rim, and where it crosses the other wall.
    leaving: Vec<(Side, EdgeId, Leaving)>,
}

impl OwnCrossings {
    /// Decides every pair of walls with a pair of cylinder faces in `pairs`.
    ///
    /// # Errors
    ///
    /// [`Operands::closed_form`]'s; the budget spent or a stop asked.
    // perf: one pass over the pairs; where some pair of cylinder walls is past a touch, one over
    // both operands' records; the distance of each seam from the other wall for a
    // pair of parallel cylinders, and the slope of each chamfer past their rims; for walls with a
    // seam or a chamfer within reach of the other, or a lens no thicker than it, a pass over both operands' faces and one closed form per pair of the two
    // walls' faces. Charged by the pair, the face scanned and the closed form;
    // the reading of a pair's necks before it is done, whether or not its walls were asked already, and so
    // the section solved for one read as two nodes, once more where its faces hold a wider record; and the edges
    // of each face of a pair so read, once a face.
    pub(crate) fn of(
        ops: Operands<'_>,
        pairs: &[(FaceId, FaceId)],
        common: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = Self::default();
        let mut widest: Option<f64> = None;
        let mut capture: Option<f64> = None;
        for &(fa, fb) in pairs {
            stop.check()?;
            let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
                continue;
            };
            let (Surface::Cylinder(ca), Surface::Cylinder(cb)) = (a.surface(), b.surface()) else {
                continue;
            };
            // A box is kept once read; the two closed forms after it are a unit each.
            budget.charge(1)?;
            if let (Some(ae), Some(be)) = (a.uv_box(), b.uv_box()) {
                let acc =
                    Accuracy::new(Length::from_mm(ops.coincidence(a.accuracy(), b.accuracy())));
                let (sa, sb, res) = (a.surface(), b.surface(), ops.a.resolution());
                if let Some(acc) = acc {
                    // A cut asks for the walls as stored ([`analytic::Places`]).
                    if common {
                        stop.check()?;
                        budget.charge(1)?;
                    }
                    let placed = common && analytic::asks_capture(sa, &ae, sb, &be, [acc; 2], res);
                    let c = match capture {
                        _ if !placed => None,
                        Some(c) => Some(c),
                        None => Some(*capture.insert(ops.paid_capture(budget, stop)?)),
                    };
                    let places = if common {
                        let capture = c.map_or_else(|| res.capture(), Length::from_mm);
                        analytic::Places::Rounded { capture }
                    } else {
                        analytic::Places::AsStored
                    };
                    let read = |acc: Accuracy, budget: &mut Budget| {
                        stop.check()?;
                        budget.charge(1)?;
                        let pay = || -> Result<(), BooleanError> {
                            stop.check()?;
                            Ok(budget.charge(1)?)
                        };
                        analytic::necks(sa, &ae, sb, &be, [acc; 2], res, places, pay)
                    };
                    let mut said = read(acc, budget)?;
                    // The section is asked for at the pair's reach where the two meet, between the faces' own and
                    // that of their widest edge or vertex: said to be two nodes only where it is at both.
                    let mut records = [None; 2];
                    if said.is_some() {
                        for (w, (side, face)) in
                            records.iter_mut().zip([(Side::A, a), (Side::B, b)])
                        {
                            *w = out.wall(ops, side, face, budget, stop)?;
                        }
                    }
                    if said == Some(Necks::Nodes) {
                        let [p, q] = records;
                        let wide = Accuracy::new(Length::from_mm(ops.coincidence(p, q)));
                        if wide != Some(acc) {
                            let at_most = match wide {
                                Some(w) => read(w, budget)?,
                                None => None,
                            };
                            said = said.filter(|_| at_most == said);
                        }
                    }
                    out.necks.insert((fa, fb), said);
                }
            }
            if out.asked.find(fa, fb).is_some() {
                continue;
            }
            budget.charge(1)?;
            let leaning = Leaning::of([ca, cb], [a, b], [ops.a, ops.b], common);
            if leaning.is_none() && thickness(ca, cb) <= 0.0 {
                continue;
            }
            // The widest reach any entity of the operands is read at: most pairs are past it.
            let widest = if let Some(w) = widest {
                w
            } else {
                budget.charge(scan(ops))?;
                let [p, q] = [ops.a, ops.b].map(|b| worst(b, b.faces()));
                *widest.insert(ops.coincidence(p, q))
            };
            if let Some(leaning) = leaning {
                let Some((faces, seams, rims)) = leaning.seams(ops, widest, budget)? else {
                    continue;
                };
                let i = out.asked.add(&faces);
                for x in rims {
                    out.crossing_rims.entry(x).or_default().push(i);
                }
                for (side, e, ends, at) in seams {
                    out.pierced.entry((side, e)).or_default().push((i, at));
                    out.edges.entry((side, e)).or_default().push(i);
                    for v in ends {
                        out.vertices.entry((side, v)).or_default().push(i);
                    }
                }
                continue;
            }
            let Some(met) = Walls::of(ops, [ca, cb], [a, b], widest, budget)? else {
                continue;
            };
            let i = out.asked.add(&met.faces);
            let Some(lines) = met.lines(ops, budget, stop)? else {
                continue;
            };
            let Some(walls) = out.asked.walls.get(i) else {
                continue;
            };
            let Some(seams) = met.seams(ops, &lines, walls) else {
                continue;
            };
            let Some(beyond) = met.beyond(ops, &lines, budget, stop)? else {
                continue;
            };
            let [wa, wb] = walls;
            let [ea, eb] = [whole_ends(ops.a, wa), whole_ends(ops.b, wb)];
            for f in ea {
                out.ends.extend(eb.iter().map(|&g| (f, g)));
            }
            let frame = met.cylinders[0].frame();
            let crossed = Crossed {
                lines,
                axis: (frame.origin(), frame.z().as_vec()),
                ends: met.ends,
                at_rim: ops.coincidence(None, None),
                thick: thickness(ca, cb) - met.slack,
            };
            out.crossed.insert(i, crossed);
            for (side, f, g) in beyond.closing {
                out.closing.insert(match side {
                    Side::A => (f, g),
                    Side::B => (g, f),
                });
            }
            for (side, e, x) in beyond.leaving {
                out.leaving.entry((side, e)).or_default().push(x);
            }
            for (side, e, f) in beyond.rims {
                out.rims.entry((side, e)).or_default().push(f);
            }
            for (side, v, f) in beyond.tips {
                out.tips.entry((side, v)).or_default().push(f);
            }
            let (mut edges, mut corners) = (beyond.edges, beyond.corners);
            for (side, e, ends) in seams {
                edges.insert((side, e));
                corners.extend(ends.map(|v| (side, v)));
            }
            for x in edges {
                out.edges.entry(x).or_default().push(i);
            }
            for x in corners {
                out.vertices.entry(x).or_default().push(i);
            }
        }
        Ok(out)
    }

    /// How the section of a wall `ed` bounds, of `side`, with the other side's face `f` is given, where the
    /// two all but meet in two nodes. A seam between two faces of its wall is read by the first, and as two nodes only
    /// where the section of each is given so: over one of them it may be traced. Where the walls are parallel to the
    /// tolerance over one, that is what is said.
    fn necks(&self, side: Side, ed: Edge<'_>, f: FaceId) -> Option<Necks> {
        let mut said = ed.fins().filter_map(|x| {
            let pair = match side {
                Side::A => (x.face, f),
                Side::B => (f, x.face),
            };
            self.necks.get(&pair).copied()
        });
        let first = said.next()?;
        said.fold(first, |got, x| match (got, x) {
            (Some(Necks::Along), _) | (_, Some(Necks::Along)) => Some(Necks::Along),
            (Some(Necks::Nodes), x) => x,
            (got, _) => got,
        })
    }

    /// The widest record of the cylinder face `face` of `side`, kept with its straight seams.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked.
    // perf: once a face, however many pairs it is in: two passes over its edges, for the straight seams and for the
    // widest record. A unit an edge pays for both.
    fn wall(
        &mut self,
        ops: Operands<'_>,
        side: Side,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Accuracy>, BooleanError> {
        if let Some((widest, _)) = self.walls.get(&(side, face.id())) {
            return Ok(*widest);
        }
        stop.check()?;
        budget.charge(face.uses().count() as u64)?;
        let body = ops.of(side);
        let seams = face.uses().map(scx_brep::Use::edge).filter(|&e| {
            let line = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            line && crate::ball_ring::seam_surface(body, e).is_some()
        });
        let seams: BTreeSet<EdgeId> = seams.map(Edge::id).collect();
        let widest = worst(body, [face].into_iter());
        self.walls
            .insert((side, face.id()), (widest, seams.into_iter().collect()));
        Ok(widest)
    }

    /// How the line `l` over `span` of a seam `ed` of `side` stands to the section of its wall with the cylinder face
    /// `f` of the other side ([`generator_past`]); `None` for any other pair, and where that is not told.
    ///
    /// **The two walls' seams at one neck are read together.** Nothing is said of a seam whose crossing is within the
    /// reach of an end of its edge, or whose two are one past each end: it has no place of its own there. A crossing
    /// that a seam of `f` runs within the reach of, itself not told, is on that one too (`shared`): the seam is cut
    /// there, but what lies between its crossings is not said to be inside the other wall. And a seam is not said to
    /// be clear of the section where the other wall's passes it and has no such place, nor where it is within the
    /// reach of the other wall as far as that goes, to both its ends: it is on its rims there, a touch between them.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked, before the other face's seams are read.
    // perf: the seams of the other face, one or two, are read once each where this one is told. A unit each.
    pub(crate) fn seam_past(
        &self,
        ops: Operands<'_>,
        (side, ed): (Side, Edge<'_>),
        (l, span): (&Line, Extent1d),
        f: Face<'_>,
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SeamPast>, BooleanError> {
        let Some(Surface::Cylinder(own)) = crate::ball_ring::seam_surface(ops.of(side), ed) else {
            return Ok(None);
        };
        let Surface::Cylinder(other) = f.surface() else {
            return Ok(None);
        };
        let necks = self.necks(side, ed, f.id());
        let Some(got) = generator_past(own, (l, span), (other, necks), reach) else {
            return Ok(None);
        };
        let body = ops.of(side.other());
        let kept = self.walls.get(&(side.other(), f.id()));
        let kept = kept
            .filter(|_| necks.is_some())
            .map_or(&[][..], |(_, seams)| seams.as_slice());
        stop.check()?;
        budget.charge(kept.len() as u64)?;
        let seams = kept.iter().filter_map(|&e| match body.edge(e)?.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(m),
                interval,
            } => Some((m, *interval)),
            _ => None,
        });
        let seams: Vec<_> = seams.collect();
        Ok(together((own, other, necks), (l, span), &seams, got, reach))
    }

    /// Whether the section of `a`'s face `fa` and `b`'s face `fb`, two walls that all but meet in two nodes, is
    /// given as the two branches that pass each other there: each turns by the node as tightly as they are near.
    pub(crate) fn pass_by_a_node(&self, fa: FaceId, fb: FaceId) -> bool {
        self.necks.get(&(fa, fb)) == Some(&Some(Necks::Branches))
    }

    /// Whether no walls were decided to cross in two lines.
    pub(crate) fn none_cross(&self) -> bool {
        self.crossed.is_empty()
    }

    /// How thick the lens of the walls of `a`'s face `fa` and `b`'s face `fb` is, at least, where they were decided
    /// to cross in two lines.
    pub(crate) fn thick(&self, [fa, fb]: [FaceId; 2]) -> Option<f64> {
        Some(self.crossed.get(&self.asked.find(fa, fb)?)?.thick)
    }

    /// The lines the walls of `f` of `side` and of `g` of the other side cross in, where they
    /// were decided to cross in two.
    pub(crate) fn lines(&self, side: Side, f: FaceId, g: FaceId) -> Option<&[Line; 2]> {
        let (fa, fb) = match side {
            Side::A => (f, g),
            Side::B => (g, f),
        };
        Some(&self.crossed.get(&self.asked.find(fa, fb)?)?.lines)
    }

    /// The pairs of walls decided to cross in two lines whose wall of `side` holds both `f` and
    /// `g`, by index: a line between the two faces parts that wall.
    pub(crate) fn parting(&self, side: Side, [f, g]: [FaceId; 2]) -> impl Iterator<Item = usize> {
        self.asked.pairs(side, f).iter().copied().filter(move |i| {
            self.crossed.contains_key(i)
                && self.asked.wall(*i, side).is_some_and(|w| w.contains(&g))
        })
    }

    /// Whether the whole of the line between `ends`, along a wall of the pair `i` of
    /// [`Self::parting`], runs at the heights both walls share: no end is past them by more than the
    /// resolution square to the end it is past, within which it is at the other wall's rim.
    pub(crate) fn beside(&self, i: usize, ends: [Point3; 2]) -> bool {
        self.crossed.get(&i).is_some_and(|c| {
            let (o, z) = c.axis;
            ends.iter().all(|&p| {
                let h = (p - o).dot(z);
                c.ends.iter().all(|[low, high]| {
                    low.at(o, p) - c.at_rim * low.stretch() <= h
                        && h <= high.at(o, p) + c.at_rim * high.stretch()
                })
            })
        })
    }

    /// Where the circle or ellipse `c` over `ivl`, a rim of the face `f` of `side`, meets the wall of `g`
    /// of the other side: the parameters of its points on the walls' two lines
    /// ([`Self::lines`]) inside the edge.
    pub(crate) fn on_rim(
        &self,
        side: Side,
        [f, g]: [FaceId; 2],
        (c, ivl): (&Curve, Extent1d),
    ) -> Option<Vec<f64>> {
        if !matches!(c, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let (fa, fb) = match side {
            Side::A => (f, g),
            Side::B => (g, f),
        };
        let met = self.crossed.get(&self.asked.find(fa, fb)?)?;
        let at = met
            .lines
            .iter()
            .filter_map(|l| at_line(c, ivl, l, met.at_rim));
        Some(at.collect())
    }

    /// The parameters at which the seam `e` of `side` meets the wall of the face `f` of the other
    /// side, a wall that leans to its own; `None` for any other edge or wall.
    pub(crate) fn pierced(&self, side: Side, e: EdgeId, f: FaceId) -> Option<&[f64]> {
        let of = self.pierced.get(&(side, e))?;
        of.iter()
            .find(|(i, _)| {
                self.asked
                    .wall(*i, side.other())
                    .is_some_and(|w| w.contains(&f))
            })
            .map(|(_, at)| at.as_slice())
    }

    /// Whether the seam `e` of `side` and the edge `x` of the other side, a seam too, cross each other's walls at one
    /// place by `p`: two seams at one angle beside the walls' common normal meet on a branch of the section. Each is
    /// apart from the other's wall but for its own crossings ([`Self::pierced`]), and where those are within `reach`
    /// of each other and of `p`, the two seams and the section meet in one point, which is on both.
    // perf: two crossings at most each, but `pierced` looks through every wall noted for the seam, uncharged: a long
    // rod across N cutters can cost N of those looks a seam. Only for a seam beside what bounds a wall it is apart from.
    pub(crate) fn cross_at_one(
        &self,
        ops: Operands<'_>,
        side: Side,
        [e, x]: [EdgeId; 2],
        p: Point3,
        reach: f64,
    ) -> bool {
        let told = |side: Side, e: EdgeId, x: EdgeId| {
            let line = ops.of(side).edge(e).and_then(|ed| match ed.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(l),
                    ..
                } => Some(l),
                _ => None,
            });
            let wall = (ops.of(side.other()).edge(x)).and_then(|x| Some(x.fins().next()?.face));
            let at = wall.and_then(|f| self.pierced(side, e, f));
            line.into_iter()
                .flat_map(move |l| at.unwrap_or_default().iter().map(|&t| l.point(t)))
                .filter(move |q| q.distance(p) <= reach)
        };
        told(side, e, x).any(|q| told(side.other(), x, e).any(|w| w.distance(q) <= reach))
    }

    /// Whether a point on `on`, the entities of each side through it, is where a seam of one of the
    /// `faces` crosses the other's wall, a wall that leans to its own ([`Self::pierced`]).
    pub(crate) fn at_a_seam(&self, on: &[Vec<On>; 2], faces: [FaceId; 2]) -> bool {
        let [a, b] = on;
        let [fa, fb] = faces;
        [(Side::A, a, fb), (Side::B, b, fa)]
            .into_iter()
            .any(|(side, on, across)| {
                on.iter().any(|x| match *x {
                    On::Edge { edge, .. } => self.pierced(side, edge, across).is_some(),
                    _ => false,
                })
            })
    }

    /// Whether the faces `fa` of `a` and `fb` of `b` are of two leaning walls with a seam in
    /// [`Self::pierced`].
    pub(crate) fn leant(&self, fa: FaceId, fb: FaceId) -> bool {
        self.asked
            .find(fa, fb)
            .is_some_and(|i| self.pierced.values().flatten().any(|(j, _)| *j == i))
    }

    /// Whether the edge `e` of `side` is a wall's rim that crosses the wall of the face `f` of the
    /// other side, a wall that leans to its own: it stands out of that wall by more than the reach,
    /// so it meets it at crossings and runs along it, or along its rim, nowhere.
    pub(crate) fn crossing_rim(&self, side: Side, e: EdgeId, f: FaceId) -> bool {
        self.meets(side, self.crossing_rims.get(&(side, e)), [f])
    }

    /// Whether the faces `f` of `a` and `g` of `b` are whole ends of two crossing walls
    /// ([`whole_ends`]). Where they lie in one plane they share the lens's end however narrow it is:
    /// the walls' crossing says so, and a width measured again (against the rims' records, or a
    /// rounding under the resolution) would leave the lens without its ends. A face trimmed by
    /// anything else may run through a corner of the lens and share none of it, so its width is
    /// measured.
    pub(crate) fn share_an_end(&self, f: FaceId, g: FaceId) -> bool {
        self.ends.contains(&(f, g))
    }

    /// Whether the edge `e` of `side` is a wall's rim and `f` of the other side a face past the rim,
    /// at `e`'s level, of a wall that wall crosses ([`Past`]): they meet where the two rims do, and
    /// `e` against that wall answers there.
    pub(crate) fn past_rim(&self, side: Side, e: EdgeId, f: FaceId) -> bool {
        self.rims.get(&(side, e)).is_some_and(|x| x.contains(&f))
    }

    /// Whether `f` of `a` and `g` of `b` are what is past a rim and the other wall, where that runs on
    /// past the rim: the two are to be intersected and clipped to their faces. At the rim the lens is as
    /// deep as the walls', no thinner than the resolution, so where the two meet they cross, however near
    /// they stand, and are never a touch. Not how they meet: past a chamfer in one curve from the one line
    /// of the walls to the other where the wall is long enough, in two pieces of it, one from each line,
    /// where the wall ends before the lens closes, and past a flare, where the lens widens, in two curves
    /// that end with the flare or the wall.
    pub(crate) fn close_the_lens(&self, f: FaceId, g: FaceId) -> bool {
        self.closing.contains(&(f, g))
    }

    /// Whether the edge `e` of `side`, at `p`, is off the other side's edge `piece`, a piece of the rim a
    /// wall ends at: `e` leaves a rim of its own wall into a chamfer, crosses the wall that ends at
    /// `piece` past `reach` from here or from that rim, and passes the rim beside it. The two are near
    /// each other here and meet nowhere: a point made of them would hold the lens's end shut at one
    /// place. Any other edge of that wall, a seam `e` crosses it on, is not passed.
    pub(crate) fn passes_the_end(
        &self,
        side: Side,
        e: EdgeId,
        p: Point3,
        reach: f64,
        piece: EdgeId,
    ) -> bool {
        self.leaving.get(&(side, e)).is_some_and(|x| {
            x.iter()
                .any(|x| x.rim.contains(&piece) && !(x.end && x.at.distance(p) <= reach))
        })
    }

    /// Whether the edge `e` of `side` crosses the other wall at a place of its own at `p`, though within
    /// reach of the corner it starts at ([`Leaving::own`]).
    pub(crate) fn off_its_corner(&self, side: Side, e: EdgeId, p: Point3, reach: f64) -> bool {
        self.leaving
            .get(&(side, e))
            .is_some_and(|x| x.iter().any(|x| x.own && x.at.distance(p) <= reach))
    }

    /// Whether the curve the lens closes on, on the faces `f` of `a` and `g` of `b`, stands past the rim
    /// `e` of `side` all along between the walls' two lines: `e` is a wall's rim at the level both faces
    /// start at. Each leaves that level for good, so the curve is at it only on both rims' circles,
    /// which cross on the lines and nowhere else.
    pub(crate) fn closes_past(&self, side: Side, e: EdgeId, [f, g]: [FaceId; 2]) -> bool {
        let across = match side {
            Side::A => g,
            Side::B => f,
        };
        self.close_the_lens(f, g) && self.past_rim(side, e, across)
    }

    /// Whether the edge `e` of `side` leaves a wall's rim into a chamfer, and the lens closes on that
    /// chamfer and `f`, one past the other wall's rim at the same level: `e` crosses `f` where it meets
    /// the closing curve, so near its own corner and the other rim's as the lens is thin there.
    pub(crate) fn meets_past_both(&self, side: Side, e: Edge<'_>, f: Face<'_>) -> bool {
        self.closes()
            && !matches!(f.surface(), Surface::Cylinder(_))
            && e.fins().all(|fin| match side {
                Side::A => self.close_the_lens(fin.face, f.id()),
                Side::B => self.close_the_lens(f.id(), fin.face),
            })
    }

    /// Whether some lens closes past a rim ([`Self::close_the_lens`]).
    pub(crate) fn closes(&self) -> bool {
        !self.closing.is_empty()
    }

    /// Whether nothing is apart: no seam or chamfer's edge from a wall, no corner, and no rim from
    /// what is past the other wall's.
    pub(crate) fn is_empty(&self) -> bool {
        self.edges.is_empty()
            && self.vertices.is_empty()
            && self.rims.is_empty()
            && self.tips.is_empty()
            && self.held.is_empty()
    }

    /// Whether the seam `e` of `side` is apart from one of `faces`, faces of the other side:
    /// from a wall, so from what bounds it.
    pub(crate) fn edge(
        &self,
        side: Side,
        e: EdgeId,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        let pairs = self.edges.get(&(side, e));
        if self.held_edges.is_empty() {
            return self.meets(side, pairs, faces);
        }
        let mut faces = faces.into_iter();
        faces.any(|f| self.held_edges.contains(&(side, e, f)) || self.meets(side, pairs, [f]))
    }

    /// Holds the edge `e` of `side`, and its ends, apart from the other side's face of the pair `faces`
    /// ([`crate::flat_dip::seams`]).
    pub(crate) fn hold(
        &mut self,
        (side, e, ends): (Side, EdgeId, [VertexId; 2]),
        [fa, fb]: [FaceId; 2],
    ) {
        let across = match side {
            Side::A => fb,
            Side::B => fa,
        };
        self.held_edges.insert((side, e, across));
        self.held_ends.extend(ends.map(|v| (side, v, across)));
        self.held.entry([fa, fb]).or_default().push((side, e));
    }

    /// The edges of the faces `faces`, of `a` and of `b`, held apart from the other of them ([`Self::hold`]).
    pub(crate) fn held(&self, faces: [FaceId; 2]) -> &[(Side, EdgeId)] {
        self.held.get(&faces).map_or(&[], Vec::as_slice)
    }

    /// Holds the vertex `v` of `side` apart from the face `f` of the other side.
    pub(crate) fn part(&mut self, side: Side, v: VertexId, f: FaceId) {
        self.tips.entry((side, v)).or_default().push(f);
    }

    /// Whether the vertex `v` of `side`, an end of a seam, is apart from one of `faces`
    /// ([`Self::edge`]).
    pub(crate) fn vertex(
        &self,
        side: Side,
        v: VertexId,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        let (tip, pairs) = (self.tips.get(&(side, v)), self.vertices.get(&(side, v)));
        if tip.is_none() && self.held_ends.is_empty() {
            return self.meets(side, pairs, faces);
        }
        let mut faces = faces.into_iter();
        faces.any(|f| {
            self.held_ends.contains(&(side, v, f))
                || tip.is_some_and(|x| x.contains(&f))
                || self.meets(side, pairs, [f])
        })
    }

    /// Whether one of `faces` is of the wall across `side`'s in one of `pairs`.
    fn meets(
        &self,
        side: Side,
        pairs: Option<&Vec<usize>>,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        let Some(pairs) = pairs else {
            return false;
        };
        let across = || {
            pairs
                .iter()
                .filter_map(|&i| self.asked.wall(i, side.other()))
        };
        faces
            .into_iter()
            .any(|f| across().any(|wall| wall.contains(&f)))
    }
}

/// The faces of both operands, as work: one scan of them.
fn scan(ops: Operands<'_>) -> u64 {
    [ops.a, ops.b]
        .iter()
        .fold(0, |n, b| n.saturating_add(b.faces().len() as u64))
}

/// The flat faces of `body` that are the whole disk the wall `own` ends at: one loop, of nothing
/// but the wall's rim (in one arc or several), run round its inside.
fn whole_ends(body: &Brep, own: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let on_wall = |e: Edge<'_>| {
        e.fins().any(|fin| own.contains(&fin.face))
            && matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_) | Curve::Ellipse(_),
                    ..
                }
            )
    };
    // each face across a rim once, however many arcs the rim is in
    let mut ends: BTreeSet<FaceId> = own
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
        .flat_map(|u| u.edge().fins())
        .map(|fin| fin.face)
        .collect();
    ends.retain(|&g| {
        body.face(g).is_some_and(|g| {
            matches!(g.surface(), Surface::Plane(_))
                && g.loops().len() == 1
                && g.uses().all(|u| on_wall(u.edge()))
                && g.record().is_bounded_region() == Some(true)
        })
    });
    ends
}

/// The parameter in `ivl` at which `c`, the circle or ellipse a plane cuts a cylinder in, runs
/// through the line `l` of that cylinder; `None` where that is outside `ivl`, or for any other curve.
/// An end of `ivl` within `reach` of that place is the place: the line may run through the end itself,
/// and its angle, rounded to the hair before the start, turns to a whole turn past it.
pub(crate) fn at_line(c: &Curve, ivl: Extent1d, l: &Line, reach: f64) -> Option<f64> {
    let (frame, [rx, ry], sense) = match c {
        Curve::Circle(c) => (c.frame(), [1.0; 2], c.sense()),
        Curve::Ellipse(c) => (c.frame(), [c.semi_x().mm(), c.semi_y().mm()], c.sense()),
        _ => return None,
    };
    let (o, z, d) = (frame.origin(), frame.z().as_vec(), l.direction());
    let w = l.origin() + d * ((o - l.origin()).dot(z) / d.dot(z)) - o;
    let t = fmath::atan2(
        w.dot(frame.y().as_vec()) * sense.sign() / ry,
        w.dot(frame.x().as_vec()) / rx,
    );
    let t = ivl.min() + (t - ivl.min()).rem_euclid(TAU);
    if t <= ivl.max() {
        return Some(t);
    }
    let p = c.point(t);
    [ivl.min(), ivl.max()]
        .map(|end| (c.point(end).distance(p), end))
        .into_iter()
        .filter(|&(gap, _)| gap <= reach)
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .map(|(_, end)| end)
}

/// The rounding of copies of the frames of `x` and `y` and of `at`.
fn rounding(x: &Cylinder, y: &Cylinder, at: Point3) -> f64 {
    rounding_of_copies(size_of(&[at, x.frame().origin(), y.frame().origin()])).mm()
}

/// How far apart the axes of `x` and `y` lean over the height from `x`'s origin to `at`.
fn lean(x: &Cylinder, y: &Cylinder, at: Point3) -> f64 {
    let (zx, zy) = (x.frame().z().as_vec(), y.frame().z().as_vec());
    let far = (at - x.frame().origin())
        .length()
        .max((at - y.frame().origin()).length());
    zx.cross(zy).length() * far
}

/// How far `p` stands from the line through `o` along the unit-length direction of `c`'s axis.
fn off(c: &Cylinder, o: Point3, p: Point3) -> f64 {
    let z = c.frame().z().as_vec();
    let d = p - o;
    (d - z * d.dot(z)).length()
}

/// How thick the lens or the crescent of two parallel walls is at its widest: not positive where
/// they are apart, one inside the other, touching or one wall, and cross nowhere.
fn thickness(x: &Cylinder, y: &Cylinder) -> f64 {
    let (r, q) = (x.radius().mm(), y.radius().mm());
    let d = off(x, x.frame().origin(), y.frame().origin());
    (r + q - d).min(d - (r - q).abs())
}

/// Whether `x` and `y` are one cylinder, to the rounding of copies at the coordinates of `at`.
fn one_wall(x: &Cylinder, y: &Cylinder, at: Point3) -> bool {
    let r = rounding(x, y, at);
    x == y
        || ((x.radius().mm() - y.radius().mm()).abs() <= r
            && off(x, x.frame().origin(), y.frame().origin()) <= r
            && lean(x, y, at) <= r)
}

/// The faces past the rim `e` of the wall face `f` that are neither flat nor more of a cylinder:
/// a chamfer or a round starts there.
fn past<'a>(body: &'a Brep, e: Edge<'_>, f: FaceId) -> Vec<Face<'a>> {
    e.fins()
        .filter(|fin| fin.face != f)
        .filter_map(|fin| body.face(fin.face))
        .filter(|g| !matches!(g.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .collect()
}

/// Whether the part of `surface` over the `v` range `[lo, hi]`, of a cone or a round (a torus) about
/// the axis of the wall `own` to `slack`, leaves the level `at` (a point on that axis's plane there,
/// and the unit vector of the axis on the side it leaves to) for good from `own`'s rim: one end of
/// the range is that rim, no other `v` of it is as low, and its other end is more than `reach` past
/// the level.
///
/// Its points at the level are then one circle about the axis, the one `own`'s rim there lies on, or
/// a part of it. A round that turns back to the level (half a tube's lip, whose outer and inner rims
/// are both at it) meets it in a second circle, which that rim says nothing of.
fn leaves_level(
    surface: &Surface,
    [lo, hi]: [f64; 2],
    own: &Cylinder,
    (at, up): (Point3, Vec3),
    reach: f64,
    slack: f64,
) -> bool {
    let (frame, size, round) = match surface {
        Surface::Cone(c) => (c.frame(), c.radius().mm(), false),
        Surface::Torus(t) => (t.frame(), t.major().mm() + t.minor().mm(), true),
        _ => return false,
    };
    if frame.z().as_vec().cross(up).length() * size > slack
        || off(own, own.frame().origin(), frame.origin()) > slack
    {
        return false;
    }
    let point = |v: f64| surface.point(Point2::new(0.0, v));
    let past = |v: f64| (point(v) - at).dot(up);
    let (p, q) = (past(lo), past(hi));
    let (rim, low, far) = if p <= q { (lo, p, q) } else { (hi, q, p) };
    // Between its ends a cone's height runs one way. A round's `v` is a turn over one, in quarter
    // arcs: its height turns round only at one quarter and at three, and is no lower between.
    let turns = [0.25, 0.75].map(|x| x + (lo - x).ceil());
    let returns = round && turns.into_iter().any(|x| x < hi && past(x) < low);
    let on_rim = (off(own, own.frame().origin(), point(rim)) - own.radius().mm()).abs() <= slack;
    low.abs() <= slack && on_rim && !returns && far > reach
}

/// The faces of `body` on a cylinder's wall, its two ends, low then high along the wall's axis from its
/// origin, and the rims a chamfer or a round starts at.
type WallFaces<'a> = (Vec<Face<'a>>, [End; 2], Vec<Past<'a>>);

/// The faces of `body` on the cylinder `wall`, where each runs whole from one end of it to the other
/// (bounded by lines along the axis from end to end, and by the wall's rims there) and all have the same
/// two ends; `None` otherwise.
fn wall_faces<'a>(body: &'a Brep, wall: &Cylinder, at: Point3) -> Option<WallFaces<'a>> {
    let axis @ (o, z) = (wall.frame().origin(), wall.frame().z().as_vec());
    let r = wall.radius().mm();
    let mut faces = Vec::new();
    let mut ends: Option<[End; 2]> = None;
    let mut beyond = Vec::new();
    for f in body.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        if !one_wall(wall, c, at) {
            continue;
        }
        let slack = rounding(wall, c, at);
        let mut rims: Vec<End> = Vec::new();
        let mut tips = Vec::new();
        for rim in f.uses().map(scx_brep::Use::edge) {
            let EdgeShape::Curve { curve, interval } = rim.shape() else {
                return None;
            };
            match curve {
                Curve::Line(_) => {
                    tips.push([interval.min(), interval.max()].map(|t| curve.point(t)));
                }
                Curve::Circle(k)
                    if k.frame().z().as_vec().cross(z).length() * k.radius().mm() <= slack =>
                {
                    let end = End::level(curve.point(interval.min()), axis);
                    let level = end.level;
                    rims.push(end);
                    let faces = past(body, rim, f.id());
                    if !faces.is_empty() {
                        beyond.push(Past { rim, level, faces });
                    }
                }
                Curve::Ellipse(k) => {
                    // a chamfer or a round from a slanted rim is read as before
                    if !past(body, rim, f.id()).is_empty() {
                        return None;
                    }
                    let (c, n) = (k.frame().origin(), k.frame().z().as_vec());
                    rims.push(End::of(c, n, axis, size_of(&[at]), slack)?);
                }
                _ => return None,
            }
        }
        let low = *rims.iter().min_by(|x, y| x.level.total_cmp(&y.level))?;
        let high = *rims.iter().max_by(|x, y| x.level.total_cmp(&y.level))?;
        // the ends meet nowhere on the wall, and every rim is one of them
        let across = (high.lean - low.lean).length() * r;
        let apart = high.level - low.level - across > slack * low.stretch().max(high.stretch());
        let whole = rims
            .iter()
            .all(|x| x.is(&low, r, slack) || x.is(&high, r, slack));
        // every line runs from the one to the other
        let runs = tips.iter().all(|t| {
            let on =
                |p: Point3, x: &End| ((p - o).dot(z) - x.at(o, p)).abs() <= slack * x.stretch();
            let [p, q] = *t;
            (on(p, &low) && on(q, &high)) || (on(q, &low) && on(p, &high))
        });
        let [l, h] = *ends.get_or_insert([low, high]);
        if !(apart && whole && runs && low.is(&l, r, slack) && high.is(&h, r, slack)) {
            return None;
        }
        faces.push(f);
    }
    Some((faces, ends?, beyond))
}

/// The least accurate record of `faces` of `body`, their edges and those edges' ends.
fn worst<'a>(body: &Brep, faces: impl Iterator<Item = Face<'a>>) -> Option<Accuracy> {
    let mut out: Option<Accuracy> = None;
    let mut take = |a: Option<Accuracy>| {
        if a > out {
            out = a;
        }
    };
    for f in faces {
        take(f.accuracy());
        for u in f.uses() {
            let e = u.edge();
            take(recorded(e.accuracy()));
            for v in e.ends().into_iter().filter_map(|v| body.vertex(v)) {
                take(recorded(v.accuracy()));
            }
        }
    }
    out
}

/// Whether `ed` is no corner of `body`: both its sides on the faces `own` of one wall, and
/// every edge at its ends a boundary of that wall (its rims) or one that leaves it into what is
/// `beyond` a rim.
fn smooth(body: &Brep, ed: Edge<'_>, own: &BTreeSet<FaceId>, beyond: &[Past<'_>]) -> bool {
    let on_wall = |e: Edge<'_>| e.fins().filter(|fin| own.contains(&fin.face)).count();
    ed.fins().count() == 2
        && on_wall(ed) == 2
        && ed.ends().into_iter().all(|v| {
            body.vertex(v)
                .is_some_and(|v| v.edges().all(|e| on_wall(e) > 0 || leaves(e, beyond)))
        })
}

/// Whether every face at `e` is one past a rim.
fn leaves(e: Edge<'_>, beyond: &[Past<'_>]) -> bool {
    e.fins().all(|fin| {
        beyond
            .iter()
            .flat_map(|p| &p.faces)
            .any(|f| f.id() == fin.face)
    })
}

/// Two walls of the operands, `a`'s then `b`'s, near enough each other to be asked.
struct Walls<'a> {
    cylinders: [&'a Cylinder; 2],
    faces: [Vec<Face<'a>>; 2],
    /// The rims of each where a chamfer or a round starts.
    past: [Vec<Past<'a>>; 2],
    /// The ends of each along `a`'s axis from its origin, low then high.
    ends: [[End; 2]; 2],
    /// The largest reach any contact of the walls' faces, edges and vertices is read at.
    reach: f64,
    /// The rounding of the comparisons.
    slack: f64,
}

impl<'a> Walls<'a> {
    /// The walls of the faces `f`, where their axes are parallel to rounding, and a seam of one
    /// stands within `widest` of the other or their lens is no thicker than it, both measured
    /// square to the walls or to a chamfer past either's rim, the nearer.
    fn of(
        ops: Operands<'a>,
        walls: [&'a Cylinder; 2],
        f: [Face<'a>; 2],
        widest: f64,
        budget: &mut Budget,
    ) -> Result<Option<Self>, BooleanError> {
        let [ca, cb] = walls;
        let at = farthest(walls, f, [ops.a, ops.b]);
        let slack = rounding(ca, cb, at);
        if lean(ca, cb, at) > slack {
            return Ok(None);
        }
        let thin = thickness(ca, cb);
        // A point `d` inside a cone's rim, in the rim's plane, is `d` times the cosine of the cone's
        // half angle from it; a round starts along the wall, no nearer than it. So the lens, and
        // the corner a seam ends in, are measured to the steepest chamfer past either wall's rim.
        let lean_of = |body: &Brep, f: &Face<'_>| {
            f.uses()
                .map(scx_brep::Use::edge)
                .flat_map(|e| past(body, e, f.id()))
                .filter_map(|g| match g.surface() {
                    Surface::Cone(c) => Some(fmath::cos(c.half_angle()).abs()),
                    _ => None,
                })
                .fold(1.0, f64::min)
        };
        let lean = lean_of(ops.a, &f[0]).min(lean_of(ops.b, &f[1]));
        let near = |gap: f64| gap * lean <= widest + slack;
        let seam_near = |f: &Face<'_>, across: &Cylinder| {
            f.uses()
                .any(|u| seam_gap(u.edge(), across).is_some_and(near))
        };
        if !near(thin) && !seam_near(&f[0], cb) && !seam_near(&f[1], ca) {
            return Ok(None);
        }
        budget.charge(scan(ops))?;
        let (Some((fa, ea, pa)), Some((fb, eb, mut pb))) =
            (wall_faces(ops.a, ca, at), wall_faces(ops.b, cb, at))
        else {
            return Ok(None);
        };
        let (o, z) = (ca.frame().origin(), ca.frame().z().as_vec());
        let (oc, zc) = (cb.frame().origin(), cb.frame().z().as_vec());
        let level = |h: f64| (oc + zc * h - o).dot(z);
        for p in &mut pb {
            p.level = level(p.level);
        }
        let mut eb = eb.map(|x| x.along((oc, zc), (o, z)));
        eb.sort_by(|x, y| x.level.total_cmp(&y.level));
        let ends = [ea, eb];
        if ends.iter().flatten().any(|x| x.slanted) && !(pa.is_empty() && pb.is_empty()) {
            return Ok(None);
        }
        let reach = ops.coincidence(
            worst(ops.a, fa.iter().copied()),
            worst(ops.b, fb.iter().copied()),
        );
        Ok(Some(Self {
            cylinders: walls,
            faces: [fa, fb],
            past: [pa, pb],
            ends,
            reach,
            slack,
        }))
    }

    /// The seams of either wall within reach of the other, each with its ends, every one
    /// farther than the reach (the straight distance the merge compares) from both `lines`;
    /// `None` where one is within it. `ids` are the walls' faces.
    fn seams(
        &self,
        ops: Operands<'_>,
        lines: &[Line; 2],
        ids: &[BTreeSet<FaceId>; 2],
    ) -> Option<Vec<(Side, EdgeId, [VertexId; 2])>> {
        let [fa, fb] = &self.faces;
        let [pa, pb] = &self.past;
        let [ca, cb] = self.cylinders;
        let [ia, ib] = ids;
        let mut out = Vec::new();
        for (side, own, wall, past, across) in
            [(Side::A, fa, ia, pa, cb), (Side::B, fb, ib, pb, ca)]
        {
            let mut seen = BTreeSet::new();
            for ed in own.iter().flat_map(|f| f.uses()).map(scx_brep::Use::edge) {
                let Some(gap) = seam_gap(ed, across) else {
                    continue;
                };
                if !seen.insert(ed.id()) || gap > self.reach + self.slack {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = ed.shape() else {
                    continue;
                };
                let p = curve.point(interval.min());
                if self.at_a_line(lines, p) {
                    return None;
                }
                if smooth(ops.of(side), ed, wall, past) {
                    out.push((side, ed.id(), ed.ends()));
                }
            }
        }
        Some(out)
    }

    /// Whether `p` is within the reach (the straight distance the merge compares) of one of `lines`.
    fn at_a_line(&self, lines: &[Line; 2], p: Point3) -> bool {
        lines
            .iter()
            .any(|l| off(self.cylinders[0], l.origin(), p) <= self.reach + self.slack)
    }

    /// What the chamfers and rounds past either wall's rims keep apart from the other wall (module
    /// docs); `None` where one starts within the reach of the other wall's end but not at it, turns
    /// back over its wall, or has a corner within the reach of one of `lines`.
    ///
    /// # Errors
    ///
    /// The budget spent or a stop asked.
    fn beyond(
        &self,
        ops: Operands<'_>,
        lines: &[Line; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Beyond>, BooleanError> {
        let frame = self.cylinders[0].frame();
        let (o, z) = (frame.origin(), frame.z().as_vec());
        let level = |p: f64, q: f64| (p - q).abs() <= self.slack;
        // square to the axis where a chamfer or a round starts at either wall's rim (`of`)
        let [ha, hb] = self.ends.map(|w| w.map(|x| x.level));
        let [pa, pb] = &self.past;
        let mut out = Beyond::default();
        let [ca, cb] = self.cylinders;
        for (side, axis, [own, theirs], ends, other, wall) in [
            (Side::A, ca, [pa, pb], ha, hb, &self.faces[1]),
            (Side::B, cb, [pb, pa], hb, ha, &self.faces[0]),
        ] {
            let body = ops.of(side);
            for p in own {
                if p.level < other[0] - self.reach || p.level > other[1] + self.reach {
                    continue;
                }
                let up = level(p.level, ends[1]);
                // the other wall ends here too, or runs on past this rim
                let [low, high] = other;
                let flush = level(p.level, if up { high } else { low });
                let between = low + self.reach < p.level && p.level < high - self.reach;
                if !flush && !between {
                    return Ok(None);
                }
                for g in &p.faces {
                    let from = (o + z * p.level, if up { z } else { -z });
                    let Some(uv) = g.uv_box() else {
                        return Ok(None);
                    };
                    let v = [uv.min().y, uv.max().y];
                    if !leaves_level(g.surface(), v, axis, from, self.reach, self.slack) {
                        return Ok(None);
                    }
                }
                // what the lens closes on: the other wall running on, or what is past its rim here
                let past = theirs.iter().filter(|q| level(q.level, p.level));
                let on: Vec<FaceId> = if flush {
                    past.flat_map(|q| &q.faces).map(|f| f.id()).collect()
                } else {
                    wall.iter().map(|f| f.id()).collect()
                };
                for g in &p.faces {
                    out.closing.extend(on.iter().map(|&h| (side, g.id(), h)));
                }
                // the other wall's rim at this level: none where it runs on
                for e in wall.iter().flat_map(|f| f.uses()).map(scx_brep::Use::edge) {
                    if let EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } = e.shape()
                        && level((c.frame().origin() - o).dot(z), p.level)
                    {
                        let theirs = side.other();
                        out.rims
                            .extend(p.faces.iter().map(|g| (theirs, e.id(), g.id())));
                        for v in e.ends() {
                            if ops
                                .of(theirs)
                                .vertex(v)
                                .is_some_and(|v| !self.at_a_line(lines, v.point()))
                            {
                                out.tips.extend(p.faces.iter().map(|g| (theirs, v, g.id())));
                            }
                        }
                    }
                }
                for v in p.rim.ends() {
                    let Some(at) = body.vertex(v) else {
                        return Ok(None);
                    };
                    if self.at_a_line(lines, at.point()) {
                        return Ok(None);
                    }
                    out.corners.insert((side, v));
                    // where the other wall runs on, it crosses the chamfer's edges past the rim
                    if flush {
                        out.edges.extend(
                            at.edges()
                                .filter(|e| leaves(*e, own))
                                .map(|e| (side, e.id())),
                        );
                    } else {
                        let end = if up { high } else { low };
                        let at_end = |e: &Edge<'_>| {
                            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                                if level((c.frame().origin() - o).dot(z), end))
                        };
                        for e in at.edges().filter(|e| leaves(*e, own)) {
                            for h in wall {
                                let rim = h.uses().map(scx_brep::Use::edge).filter(at_end);
                                let rim = rim.map(Edge::id).collect();
                                let to = (*h, end, rim);
                                let x = self.leaving(ops, e, at, to, budget, stop)?;
                                out.leaving.extend(x.map(|x| (side, e.id(), x)));
                            }
                        }
                    }
                }
            }
        }
        Ok(Some(out))
    }

    /// Where the edge `e`, which leaves a rim at `corner`, crosses the face `wall` of the other wall,
    /// whose end is at the height `end`, on the pieces `rim`; `None` where it crosses it nowhere or more than once.
    fn leaving(
        &self,
        ops: Operands<'_>,
        e: Edge<'_>,
        corner: Vertex<'_>,
        (wall, end, rim): (Face<'_>, f64, Vec<EdgeId>),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Leaving>, BooleanError> {
        let (EdgeShape::Curve { curve, interval }, Surface::Cylinder(c), Some(uv)) =
            (e.shape(), wall.surface(), wall.uv_box())
        else {
            return Ok(None);
        };
        budget.charge(1)?;
        let res = ops.a.resolution();
        // the corner is apart from the wall, however near
        let apart = e.ends().map(|v| v == corner.id());
        let hits = match scx_surface::intersect_curve_apart(
            curve,
            interval,
            wall.surface(),
            &uv,
            res,
            apart,
            budget,
            stop,
        ) {
            Ok(hits) => hits,
            Err(SurfaceError::Exhausted(e)) => return Err(BooleanError::of_budget(e)),
            Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
            // not told: the edge against the wall is read as before
            Err(_) => return Ok(None),
        };
        let corner = corner.point();
        let [
            CurveSurfaceHit::Point {
                point: p,
                contact: HitContact::Crossing,
                ..
            },
        ] = hits.as_slice()
        else {
            return Ok(None);
        };
        let frame = self.cylinders[0].frame();
        let (o, z) = (frame.origin(), frame.z().as_vec());
        // past the other wall's end the edge leaves through what is there, near the rim or not
        let height = |p: Point3| (p - o).dot(z);
        if (height(*p) - end) * (end - height(corner)) > 0.0 {
            return Ok(None);
        }
        // how far a point is from the rim at the other wall's end
        let off_rim = |p: Point3| {
            let out = off(c, c.frame().origin(), p) - c.radius().mm();
            fmath::hypot(out, height(p) - end)
        };
        let (back, on) = (p.distance(corner), off_rim(*p));
        // Within reach of both, two places apart: at the end. From here to where the curve the two faces
        // meet in reaches that rim, the wall between is thinner than the resolution: joined to the
        // corner, all of that strip would stay in the body.
        let own = back > self.reach || (on <= self.reach && off_rim(corner) > self.reach);
        let at = if own { *p } else { corner };
        Ok(Some(Leaving {
            rim,
            at,
            own: own && back <= self.reach,
            end: off_rim(at) <= self.reach,
        }))
    }

    /// A height both walls share over `p`, along the axis through `o` along `z`: no more than they do, of each
    /// wall's ends as stored on one of its faces. Another face's rim is that end to rounding.
    fn common(&self, axis: (Point3, Vec3), p: Point3) -> f64 {
        let [[a0, a1], [b0, b1]] = self.ends.map(|w| w.map(|x| x.over(axis, p)));
        (Ivl::from(a1.lo.min(b1.lo)) - Ivl::from(a0.hi.max(b0.hi))).lo
    }

    /// The two lines the walls cross in, where that is their whole answer and each runs over
    /// the whole height they share there; `None` for any other, and where they share none.
    ///
    /// The height shared over a place is the least of two planes' heights less the greatest of two others', so between
    /// the lines it is no less than at the lower of the two. The walls stand off the plane through the lines by up to
    /// [`bulge`], and the height changes over that by no more than two ends' slants make of it. The height at each line is a proved
    /// lower bound ([`Self::common`]): a pair not proved to share one is not decided.
    ///
    /// # Errors
    ///
    /// [`Operands::closed_form`]'s; the budget spent or a stop asked.
    fn lines(
        &self,
        ops: Operands<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Line; 2]>, BooleanError> {
        let (o, z) = (
            self.cylinders[0].frame().origin(),
            self.cylinders[0].frame().z().as_vec(),
        );
        let steep = steepest(&self.ends);
        let [ca, cb] = self.cylinders;
        let slanted = self.ends.iter().flatten().any(|x| x.slanted);
        let far = match bulge(ca, cb, self.slack) {
            Some(far) => far,
            None if slanted => return Ok(None),
            None => 0.0,
        };
        let bulge = 2.0 * (steep * steep - 1.0).max(0.0).sqrt() * far;
        let slack = self.slack * steep;
        // Where a slanted end and the other wall's are neither one plane nor clear of each other
        // all over the lens, the lens ends on both, and which is its end changes inside it.
        let [ra, rb] = self.cylinders.map(|c| c.radius().mm());
        let r = ra.max(rb);
        let clear = |lines: &[Line]| {
            let [[a0, a1], [b0, b1]] = &self.ends;
            [(a0, b0), (a1, b1)].into_iter().all(|(x, y)| {
                let bar =
                    self.reach * x.stretch().max(y.stretch()) + (x.lean - y.lean).length() * far;
                let past = |l: &Line| x.at(o, l.origin()) - y.at(o, l.origin());
                !(x.slanted || y.slanted)
                    || x.is(y, r, self.slack)
                    || lines.iter().all(|l| past(l) > bar)
                    || lines.iter().all(|l| past(l) < -bar)
            })
        };
        let mut lines = Vec::with_capacity(2);
        for f in &self.faces[0] {
            for g in &self.faces[1] {
                stop.check()?;
                budget.charge(1)?;
                let (Some(fe), Some(ge)) = (f.uv_box(), g.uv_box()) else {
                    return Ok(None);
                };
                let found = ops.closed_form(
                    [f.surface(), g.surface()],
                    [&fe, &ge],
                    f.accuracy(),
                    g.accuracy(),
                    Rims::default(),
                )?;
                let curves = match found {
                    Closed::Solved(Intersection::Pieces { curves, points })
                        if points.is_empty() =>
                    {
                        curves
                    }
                    Closed::Solved(Intersection::Empty) => continue,
                    _ => return Ok(None),
                };
                for c in curves {
                    let Curve::Line(l) = c.curve else {
                        return Ok(None);
                    };
                    let tips = [c.span.min(), c.span.max()].map(|t| (l.point(t) - o).dot(z));
                    let [lo, hi] = shared(&self.ends, o, l.origin());
                    let whole = tips[0].min(tips[1]) <= lo + slack
                        && tips[0].max(tips[1]) >= hi - slack
                        && self.common((o, z), l.origin()) > self.reach + bulge + 2.0 * slack;
                    if c.contact != Contact::Transversal || !whole {
                        return Ok(None);
                    }
                    lines.push(l);
                }
            }
        }
        Ok(<[Line; 2]>::try_from(lines).ok().filter(|l| clear(l)))
    }
}

/// The steepest lean, as a sine, at which a seam of one wall runs along the other: it stands within
/// the reach of it over at least a hundred reaches there. A steeper seam passes through the reach
/// in a step, and is read as any line that crosses a wall, but by the axes' common normal.
const NEARLY_ALONG: f64 = 1e-2;

/// The roundings of the largest coordinate a height between two walls is known to: two origins, a
/// direction and a point are each stored to half a unit, and three products of them are summed.
const ROUNDINGS: f64 = 16.0;

/// How a cylinder's seam within the reach of another wall stands to the section of the two walls,
/// as [`OwnCrossings::seam_past`] reads it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum SeamPast {
    /// It dips through the wall, and the section stands off it between its two crossings.
    Cuts {
        /// Whether the section's two branches part at the neck beside it, farther than the reach. Where
        /// they do not they meet in a node there, which the seam passes by.
        parted: bool,
        /// Where along the line it crosses each, for walls of one radius: places **on the section**, not on the
        /// stored line. They are where the generator of the seam's own wall as far across it as the stored
        /// line crosses the other wall, both walls read from their stored axes, as the section is. The stored
        /// line stands off that generator by a rounding of its places, and its own crossings with the other
        /// wall stand off these by more than the reach where that is far out. Each is known to within half the
        /// reach. `None` for walls of radii too unlike for the closed form: a caller reads those off the stored line.
        at: Option<[f64; 2]>,
        /// Whether a seam of the other wall runs within the reach of one of those places and is itself not told
        /// ([`OwnCrossings::seam_past`]): the two seams run along each other there, and the stretch between the
        /// places is not this wall's alone.
        shared: bool,
    },
    /// It is proved outside the wall, and the section stays off it.
    Clear,
}

/// How the line `l` over `span`, a generator of the cylinder `own` as a seam of it is, near the wall `other`, stands to the
/// section of the two walls there, however shallow it dips or passes (#698, row `PF9974`); `None`
/// where the section is by the seam within `reach`, or that is not decided: a touch, read as before.
///
/// A seam bounds nothing: what it meets is the section, wherever the seam was put on its wall. Every
/// generator of the wall passes `other`'s axis at one height along the axes' common normal, the
/// farther off it the nearer to the crest, and the section turns back at the generator that
/// just touches `other`, at the height `out`. Where the crest is lower than that no generator does:
/// the section runs past the seam in two open branches, and a seam's two crossings, one on each, are
/// as far apart as the branches are there. Else the section comes to that generator and goes back,
/// and the seam meets it, or clears it, only where it stands off that generator by more than `reach`.
///
/// Branches that come within the reach of the crest meet there, in a node as far as the resolution tells;
/// so do those of walls on axes apart that go by it on a bend too tight to be told
/// (`scx_ssi::general::neck_is_corner`, the tracer's own test: it ends the curves in one node there). A
/// seam whose crossings are by the node touches it: `None`. Walls on one centre reach past each other
/// alike on either side, and the tracer parts them at any gap.
///
/// **What is stored, what is on the section.** Of the seam only how far across its wall it stands is taken
/// from the stored line, and that over `span` it keeps to its wall (`stray`, how far it leaves it, is added
/// to every distance asked). For walls of radii too unlike for the closed form (`necks` is `None`) its height is
/// the stored line's too, and where it crosses is not said: a caller takes the line's own crossings, and only
/// where their two enclosures stand more than the reach apart (`faceface::proved_cylinder_crossings`), so
/// branches nearer each other than that stay a touch. For walls of one radius, and those nearly so whose section is given in closed form from the
/// axes (`necks`), the height is the generator's there, and the crossings said
/// ([`SeamPast::Cuts`]) are the section's, from the axes' signed distance ([`analytic::axes_apart`]).
///
/// `Clear` lets a caller drop a contact, so both its ends' generators clear the turn, and for walls read off the
/// stored line all of that is proved outside `other`. For the rest it is the generator that is outside.
///
/// Each number here is known to a rounding of the largest coordinate (`round`). Beside a node that moves
/// a branch by far more than itself: by the change of `sqrt(2 r h)` where the crest is `h` off. A pair
/// read off the stored line whose branches it moves by more than the reach is not told from one that
/// touches: `None`. (Equal radii meet in the node itself, which is no matter of a gap.)
///
/// A wall on an axis apart whose crest stands past the other wall by no more than the reach shares
/// less than the resolution with it there: `None`, wherever its seam is. So for walls that face
/// each other there, and nearly parallel ones keep [`Leaning`]'s reading.
// perf: a few products per tangent hit or stretch of a cylinder's seam, and a root's enclosure for one
// that passes outside.
fn generator_past(
    own: &Cylinder,
    (l, span): (&Line, Extent1d),
    (other, necks): (&Cylinder, Option<Necks>),
    reach: f64,
) -> Option<SeamPast> {
    let [z, w] = [own, other].map(|c| c.frame().z().as_vec());
    let n = z.cross(w);
    let sine = n.length();
    if sine <= NEARLY_ALONG || necks == Some(Necks::Along) {
        return None;
    }
    let n = n / sine;
    let across = n.cross(z);
    let (o, q) = (own.frame().origin(), other.frame().origin());
    let (r, big) = (own.radius().mm(), other.radius().mm());
    let tips = [span.min(), span.max()].map(|t| l.point(t));
    let far = (tips.iter().chain([&o, &q]))
        .flat_map(|p| [p.x, p.y, p.z])
        .chain([r, big])
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let round = ROUNDINGS * f64::EPSILON * far;
    // Each end in the plane square to the wall's axis: along the common normal, and across it.
    // A section given as the nodes of two ellipses is read as that whatever its radii are: some walls that touch
    // at one neck and pass each other at the other are given so too (`analytic::necks`).
    let nodes = necks == Some(Necks::Nodes);
    // Walls whose section the closed form gives (`necks`), and walls of one radius, are read from their axes; any
    // others off the stored line.
    #[allow(clippy::float_cmp)]
    let unlike = r != big && necks.is_none();
    // For walls read from their axes the line's place from the axis is a difference of stored places near each
    // other, taken first: a point worked out far out is rounded there.
    let from = l.origin() - o;
    let ends = [(span.min(), tips[0]), (span.max(), tips[1])].map(|(t, p)| {
        let p = if unlike {
            p - o
        } else {
            from + l.direction() * t
        };
        [p.dot(n), p.dot(across)]
    });
    let [[h0, a0], [h1, a1]] = ends;
    let moved = fmath::hypot(h1 - h0, a1 - a0);
    // Between its ends the line stands off the wall by no more than at them and a chord's sag.
    let stray = ends
        .iter()
        .map(|[h, a]| (fmath::hypot(*h, *a) - r).abs())
        .fold(0.0, f64::max)
        + moved * moved / (8.0 * r)
        + round;
    if stray > reach {
        return None;
    }
    let apart = if unlike {
        (o - q).dot(n)
    } else {
        analytic::axes_apart(own, other)?
    };
    let side = if h0 + apart < 0.0 { -1.0 } else { 1.0 };
    let (up, out) = ([side * h0, side * h1], big - side * apart);
    if up[0].min(up[1]) <= 0.0 {
        return None;
    }
    // How far the crest stands past the other wall: the radii's difference, exact for walls this near, and the
    // axes' distance, which a sum with a radius would round away.
    let past = if unlike {
        r - out
    } else {
        (r - big) + side * apart
    };
    // At the neck where one wall touches the other the two crests are one place.
    let touched = necks == Some(Necks::One) && past.abs() <= ((r - big) - side * apart).abs();
    let past = if nodes || touched { 0.0 } else { past };
    // Of walls on axes apart, one side alone comes to the other wall there. Walls read off the stored line are on
    // axes apart: were they not, their radii would be too far apart for one to come this near.
    if (unlike || apart.abs() > reach) && past > 0.0 && past <= reach + round {
        return None;
    }
    // Half the way between the branches at the crest, or across the lens it stands in.
    let half = |h: f64| (2.0 * r.min(big) * h.max(0.0)).sqrt();
    // How deep a wall stands past the other. Of walls on axes apart the tracer reads it off the two walls
    // where they stand nearest each other, to its own rounding of that place's coordinates; on one centre
    // it is the radii's difference. Nothing is told of branches that moves by more than the reach.
    let (c, along) = (z.dot(w), (q - o).dot(z - w * z.dot(w)) / (sine * sine));
    let crest = o + z * along + n * (side * r);
    let scale = crest.x.abs().max(crest.y.abs()).max(crest.z.abs());
    let blur = if apart.abs() > reach {
        scx_ssi::general::height_rounding(scale)
    } else {
        round
    };
    if unlike && past.abs() < reach && half(past.abs() + blur) - half(past.abs()) > reach {
        return None;
    }
    // For walls read from their axes a generator's height follows from how far across it stands: it is
    // `a^2 / (r + h)` under the crest, and `past` over the turning one there, two small numbers whose difference is kept as one
    // (`deep`, how far under the turning generator each end's stands). They are differences of places near each
    // other, known to a rounding of the walls' own size wherever the pair stands. So the section is read here
    // as it is traced, from the stored axes. Where the operation is given that as the nodes of axes that
    // meet (`necks`), so is the seam.
    let size = (o - q).length() + r + from.length() + l.direction().length() * far_along(span);
    let grain = ROUNDINGS * f64::EPSILON * size;
    let high_at = |a: f64| ((r - a) * (r + a)).max(0.0).sqrt();
    let under = |a: f64| a * a / (r + high_at(a));
    // The axes' distance is an exact sum, rounded, over a length.
    let over = Ivl::from(past)
        + Ivl::new(-1.0, 1.0)
            * Ivl::from(ROUNDINGS * f64::EPSILON * ((r - big).abs() + apart.abs()));
    // How far under the turning generator any of the generators `across` stands.
    let depth = |across: Ivl| sag(across, r) - over;
    // What the height of the generator `a` across, known to `grain` there, is known to.
    let doubt = |a: f64| {
        let (at, d) = (under(a) - past, depth(Ivl::new(a - grain, a + grain)));
        (d.hi - at).max(at - d.lo)
    };
    let (up, deep, round) = if unlike {
        (up, up.map(|h| out - h), round)
    } else {
        let round = match necks {
            Some(Necks::Nodes) => 0.0,
            Some(Necks::Branches) => doubt(a0).max(doubt(a1)),
            // Traced by the general method, which knows a height no closer than this, or nearly the tee.
            Some(Necks::One | Necks::Along) | None => grain,
        };
        let under = [a0, a1].map(under);
        (under.map(|u| r - u), under.map(|u| u - past), round)
    };
    let [shallow, deepest] = [deep[0].min(deep[1]), deep[0].max(deep[1])];
    // Where the generator crosses the other wall: as far across that wall's axis either way. Only a seam that
    // stands under the turning generator crosses it at all.
    let at = if unlike || shallow <= 0.0 {
        None
    } else {
        let over = (!nodes).then_some(over);
        Some(section_crossings((own, other), (l, span), over, reach)?)
    };
    let bar = reach + stray + moved;
    let chord = || match at {
        Some([t0, t1]) => (t1 - t0) * l.direction().length(),
        None => crate::faceface::proved_chord(l, other),
    };
    // The section's own answer counts: its branches part where the whole neck is past the
    // tolerance, of which half is on this side.
    let branches = necks == Some(Necks::Branches);
    if past <= round {
        // No generator turns back, as far as is known. Where the branches come within the reach of the
        // crest, or go by it on a bend too tight for the tracer, they meet there: a seam by that node is a
        // touch, unless its crossings stand off it. A generator `a` across from the crest stands
        // `a^2 / (r + h)` under it, which the difference of the two heights loses far out; how far along it
        // the crossings are is taken as little as the rounding lets it be.
        let from = |h: f64, a: f64| {
            let under = (a * a / (r + h) - past - round).max(0.0);
            (under * (out + h + 2.0 * side * apart)).max(0.0).sqrt() / sine
        };
        let neck = from(r, 0.0);
        let form = [c * c / big - 1.0 / r, c * sine / big, sine * sine / big];
        let corner =
            || scx_ssi::general::neck_is_corner((past + blur).min(-f64::MIN_POSITIVE), form, reach);
        let meets = !branches && neck <= reach || apart.abs() > reach && past < 0.0 && corner();
        // The node is on a seam whose line passes within the reach of it, though the crossings beside it
        // are up to `sqrt 2` times as far off.
        let by_it = |(h, [_, a]): (f64, [f64; 2])| {
            a.abs() <= bar || fmath::hypot(a, from(h, a)) <= bar.max(2.0 * neck)
        };
        // The other wall's seam may pass at the middle of the dip, where this one is nearest its axis: each
        // crossing has to be proved farther than the reach from there too, its own enclosure counted, or
        // stage 3 takes one of them for that place.
        let node =
            meets && (up.into_iter().zip(ends).any(by_it) || shallow > 0.0 && chord() <= 2.0 * bar);
        return (shallow > 0.0 && !node).then_some(SeamPast::Cuts {
            parted: !meets,
            at,
            shared: false,
        });
    }
    // Where the turning generators are, across from the crest, to the rounding of the height; how far an
    // end's own generator stands off them is asked by its height too, which tells more low on the wall.
    let turn = |h: f64| (h.max(0.0) * (r + out)).sqrt();
    let [near, far] = [turn(past - round), turn(past + round)];
    let off = |(d, [_, a]): (f64, [f64; 2])| {
        fmath::hypot(d, (near - a.abs()).max(a.abs() - far).max(0.0))
    };
    if deep.into_iter().zip(ends).any(|e| off(e) <= bar) {
        return None;
    }
    if shallow > 0.0 {
        let parted = branches || turn(past) > reach;
        Some(SeamPast::Cuts {
            parted,
            at,
            shared: false,
        })
    } else {
        (deepest < 0.0 && (!unlike || crate::faceface::line_outside_cylinder(l, other)))
            .then_some(SeamPast::Clear)
    }
}

/// What the reading `got` of the seam `l` over `span` of `own` comes to beside those of `seams`, the seams of `other`
/// ([`OwnCrossings::seam_past`]).
fn together(
    (own, other, necks): (&Cylinder, &Cylinder, Option<Necks>),
    (l, span): (&Line, Extent1d),
    seams: &[(&Line, Extent1d)],
    got: SeamPast,
    reach: f64,
) -> Option<SeamPast> {
    let theirs = |m: &Line, on: Extent1d| generator_past(other, (m, on), (own, necks), reach);
    match got {
        SeamPast::Cuts { at: None, .. } => Some(got),
        SeamPast::Cuts {
            at: Some(at),
            parted,
            ..
        } => placed((l, span), at, reach).then(|| {
            let shared = seams.iter().any(|&(m, on)| {
                at.iter().any(|&t| beside(m, on, l.point(t)) <= reach) && theirs(m, on).is_none()
            });
            SeamPast::Cuts {
                parted,
                at: Some(at),
                shared,
            }
        }),
        SeamPast::Clear => {
            let touch = runs_along((l, span), other, seams, reach)
                || seams.iter().any(|&(m, on)| {
                    pass_within((l, span), (m, on), reach)
                        && match theirs(m, on) {
                            Some(SeamPast::Cuts { at: Some(at), .. }) => {
                                !placed((m, on), at, reach)
                            }
                            _ => false,
                        }
                });
            (!touch).then_some(got)
        }
    }
}

/// Whether the places `at` of the line `l` can be used over `span`: neither is within `reach` of an end of it, and
/// they are not one past each end.
fn placed((l, span): (&Line, Extent1d), [t0, t1]: [f64; 2], reach: f64) -> bool {
    let slack = reach / l.direction().length();
    let (lo, hi) = (span.min(), span.max());
    let by_an_end = [t0, t1]
        .iter()
        .any(|t| (t - lo).abs() <= slack || (t - hi).abs() <= slack);
    !(by_an_end || t0 < lo && t1 > hi)
}

/// Whether the line `l` over `span` is within `reach` of the wall `other` at both ends of that wall, which its own
/// `seams` run to, or as near them as the line comes.
fn runs_along(
    (l, span): (&Line, Extent1d),
    other: &Cylinder,
    seams: &[(&Line, Extent1d)],
    reach: f64,
) -> bool {
    let (q, w) = (other.frame().origin(), other.frame().z().as_vec());
    let rise = l.direction().dot(w);
    let near = |p: Point3| {
        let t = (p - l.origin()).dot(w) / rise;
        let from = l.point(t.clamp(span.min(), span.max())) - q;
        ((from - w * from.dot(w)).length() - other.radius().mm()).abs() <= reach
    };
    rise.abs() > 0.0
        && seams
            .iter()
            .any(|(m, on)| near(m.point(on.min())) && near(m.point(on.max())))
}

/// How far `p` stands from the line `l` over `span`.
fn beside(l: &Line, span: Extent1d, p: Point3) -> f64 {
    let d = l.direction();
    let t = (p - l.origin()).dot(d) / d.dot(d);
    (p - l.point(t.clamp(span.min(), span.max()))).length()
}

/// Whether two lines pass within `reach` of each other where they are nearest, there on both their spans. Lines that
/// run alike do not pass.
fn pass_within((l, on): (&Line, Extent1d), (m, along): (&Line, Extent1d), reach: f64) -> bool {
    let (d, e) = (l.direction(), m.direction());
    let n = d.cross(e);
    let nn = n.dot(n);
    if nn <= 0.0 {
        return false;
    }
    let near = l.point((m.origin() - l.origin()).cross(e).dot(n) / nn);
    beside(l, on, near) <= reach && beside(m, along, near) <= reach
}

/// How far under the crest of a wall of radius `r` its generators `across` from there stand, `r - sqrt(r^2 - a^2)`:
/// it grows with the distance to either side, so it is least at the crest itself where that is among them.
fn sag(across: Ivl, r: f64) -> Ivl {
    let r = Ivl::from(r);
    let of = |a: f64| {
        let a = Ivl::from(a.min(r.lo));
        a.square() / (r + ((r - a) * (r + a)).sqrt())
    };
    of(across.mig()).hull(of(across.mag()))
}

/// Where along the line `l` over `span`, a seam of `own`, the generators as far across that wall as it stands
/// cross `other` ([`SeamPast::Cuts::at`]). `over` is how far the crest of `own` stands over the turning generator,
/// for walls whose section passes there in branches; `None` where the section is given as two ellipses that cross
/// in nodes, which a generator meets as far across the other wall as it stands across its own.
///
/// Near that one a rounding of the height moves a crossing by far more than itself, and a line whose origin is far
/// from its seam has no parameter nearer to a place than a rounding of that distance. So each is enclosed from the
/// stored places to the parameter given out: `None` where one may stand off its crossing by more than half the reach.
fn section_crossings(
    (own, other): (&Cylinder, &Cylinder),
    (l, span): (&Line, Extent1d),
    over: Option<Ivl>,
    reach: f64,
) -> Option<[f64; 2]> {
    let dot = |p: Vec3<Ivl>, q: Vec3<Ivl>| p.x * q.x + p.y * q.y + p.z * q.z;
    let cross = |p: Vec3<Ivl>, q: Vec3<Ivl>| {
        Vec3::new(
            p.y * q.z - p.z * q.y,
            p.z * q.x - p.x * q.z,
            p.x * q.y - p.y * q.x,
        )
    };
    let [z, w] = [own, other].map(|c| c.frame().z().as_vec().map(Ivl::from));
    let n = cross(z, w);
    let d = l.direction().map(Ivl::from);
    // The line's origin and direction along `v`, from the axis of `c`, `v` at right angles to that.
    let along = |c: &Cylinder, v: Vec3<Ivl>| {
        let (p, o) = (l.origin(), c.frame().origin());
        let from = Vec3::new(
            Ivl::difference(p.x, o.x),
            Ivl::difference(p.y, o.y),
            Ivl::difference(p.z, o.z),
        );
        let size = dot(v, v).sqrt();
        [dot(from, v) / size, dot(d, v) / size]
    };
    let [from, rate] = along(own, cross(n, z));
    let [a0, a1] = [span.min(), span.max()].map(|t| from + rate * Ivl::from(t));
    let across = a0.hull(a1);
    let half = if let Some(over) = over {
        // Half the chord of the other wall that deep under its crest.
        let deep = sag(across, own.radius().mm()) - over;
        (deep * (Ivl::from(2.0 * other.radius().mm()) - deep)).sqrt()
    } else {
        Ivl::new(across.mig(), across.mag())
    };
    let [from, rate] = along(other, cross(n, w));
    let speed = dot(d, d).sqrt();
    let told = |k: Ivl| {
        let t = (k - from) / rate;
        let at = t.mid();
        (((t - Ivl::from(at)) * speed).mag() <= 0.5 * reach).then_some(at)
    };
    let [s, t] = [told(Ivl::from(0.0) - half)?, told(half)?];
    Some([s.min(t), s.max(t)])
}

/// The farthest parameter of `span` from 0.
fn far_along(span: Extent1d) -> f64 {
    span.min().abs().max(span.max().abs())
}

/// Whether `x` and `y` are cylinders that lean to each other by no more than [`NEARLY_ALONG`], whose seams
/// [`OwnCrossings::seam_past`] does not read.
pub(crate) fn lean_slightly(x: &Surface, y: &Surface) -> bool {
    let (Surface::Cylinder(x), Surface::Cylinder(y)) = (x, y) else {
        return false;
    };
    let [z, w] = [x, y].map(|c| c.frame().z().as_vec());
    z.cross(w).length() <= NEARLY_ALONG
}

/// Whether `x` and `y` are cylinders on nearly one axis: the axes lean to each other by no more than
/// [`NEARLY_ALONG`], each wall's origin inside the other. Two that lie side by side, or that graze from
/// outside, are none.
pub(crate) fn on_nearly_one_axis(x: &Surface, y: &Surface) -> bool {
    let (Surface::Cylinder(x), Surface::Cylinder(y)) = (x, y) else {
        return false;
    };
    let [z, w] = [x, y].map(|c| c.frame().z().as_vec());
    let sine = z.cross(w).length();
    let least = x.radius().mm().min(y.radius().mm());
    let [o, q] = [x, y].map(|c| c.frame().origin());
    sine > 0.0 && sine <= NEARLY_ALONG && off(x, o, q) < least && off(y, q, o) < least
}

/// Two walls whose axes lean to each other, `a`'s then `b`'s.
struct Leaning<'a> {
    cylinders: [&'a Cylinder; 2],
    /// Whether the lean is no more than [`NEARLY_ALONG`].
    slight: bool,
    /// Whether a seam by the axes' common normal is asked too (PF9121): for a union or a common
    /// part. A subtraction would keep the film between the two branches, under the resolution thick:
    /// pinched at its corners, or a shell with no outward side. It is read as before.
    common: bool,
    /// The farthest point of either, for the rounding.
    at: Point3,
}

/// A seam of one of two leaning walls with its ends, and the parameters its line crosses the
/// other wall's cylinder at.
type Pierced = (Side, EdgeId, Vec<VertexId>, Vec<f64>);

/// The faces of two leaning walls, their seams apart from the other wall, and the rims that cross
/// it.
type Leant<'a> = ([Vec<Face<'a>>; 2], Vec<Pierced>, Vec<(Side, EdgeId)>);

impl<'a> Leaning<'a> {
    /// The walls of the faces `f`, where their axes are not parallel to rounding.
    fn of(
        cylinders: [&'a Cylinder; 2],
        f: [Face<'_>; 2],
        bodies: [&Brep; 2],
        common: bool,
    ) -> Option<Self> {
        let [ca, cb] = cylinders;
        let [za, zb] = cylinders.map(|c| c.frame().z().as_vec());
        let slight = za.cross(zb).length() <= NEARLY_ALONG;
        // Steeper walls are near each other along a line only by the axes' common normal, where both
        // are as far from their own axis; the axes stand no farther apart there than each radius.
        if !(slight || common && by_the_normal(ca, cb)) {
            return None;
        }
        let at = farthest(cylinders, f, bodies);
        (lean(ca, cb, at) > rounding(ca, cb, at)).then_some(Self {
            cylinders,
            slight,
            common,
            at,
        })
    }

    /// The faces of both walls, and the seams of either that come within the reach of the other
    /// wall at a height both share and are apart from it all the same, and the rims that cross it;
    /// `None` where no seam does, or where a wall is not whole rectangles or, at an end of the
    /// shared heights, does not stand out of the other or inside it by more than the reach (the
    /// rims there are one within the resolution), or is in it at both, or where the axis of one is
    /// outside the other: two walls that graze from outside may share a lens under the resolution,
    /// which is a touch, and no crescent.
    ///
    /// Such a seam meets the other wall where its line crosses it ([`Dip`]): once, or twice
    /// where it dips along a branch of the section between the two. One that crosses nowhere is on one
    /// side all along, and is read as before.
    ///
    /// An end of the shared heights is read as apart where the section passes the line there farther
    /// than the reach. The line is `|h|` off the other wall, and over the reach round it that height
    /// changes along its own wall by about the reach times the sine of the angle between the two normals;
    /// `part` is an allowance for the radii's difference and the square of the reach. The axes' tilt turns
    /// the two normals a little apart as well, at equal radii too, and is not in it: a reading, no bound.
    /// An end that is not apart is only one not excluded. It takes a crossing away where the section stays
    /// by the line all the way from the end to it (read at quarters of the way): that crossing is the
    /// end, and no other place. Where it stays by the line to both, the first is; where to neither,
    /// neither is.
    ///
    /// `None` too where a seam of either is within the reach of a node of the section, along the axes'
    /// common normal: the seam and the node are one place.
    ///
    /// Where the axes pass each other and the line is by their common normal, within the reach of the
    /// other wall and no branch of the section near it, it lies between the two branches or outside
    /// both, at any lean (PF9121): it crosses the wall at each, or nowhere and is apart from it all
    /// along. So such a seam is asked by the normal too, and of steeper walls no other is. `None` for a
    /// wall cut already by the normal (rods joined in turn): three walls run within the reach of each
    /// other where its seam ends, and a crossing read for the seam alone contradicts the cut's edges.
    fn seams(
        &self,
        ops: Operands<'a>,
        widest: f64,
        budget: &mut Budget,
    ) -> Result<Option<Leant<'a>>, BooleanError> {
        let [ca, cb] = self.cylinders;
        let slack = rounding(ca, cb, self.at);
        budget.charge(scan(ops))?;
        let (Some((fa, ea, _)), Some((fb, eb, _))) = (
            wall_faces(ops.a, ca, self.at),
            wall_faces(ops.b, cb, self.at),
        ) else {
            return Ok(None);
        };
        if ea.iter().chain(&eb).any(|x| x.slanted) {
            return Ok(None);
        }
        let [h, k] = [ea, eb].map(|w| w.map(|x| x.level));
        let (o, z) = (ca.frame().origin(), ca.frame().z().as_vec());
        let (oc, zc) = (cb.frame().origin(), cb.frame().z().as_vec());
        let k = k.map(|h| (oc + zc * h - o).dot(z));
        let over = [h[0].max(k[0].min(k[1])), h[1].min(k[0].max(k[1]))];
        let reach = ops.coincidence(
            worst(ops.a, fa.iter().copied()),
            worst(ops.b, fb.iter().copied()),
        );
        if reach > widest || self.slight && over[1] - over[0] <= reach {
            return Ok(None);
        }
        // At a height of `a`'s axis `b`'s section is no wider than its radius over the cosine, and
        // the same the other way: each wall stands out of the other by the axes' distance there
        // less the difference of those radii, at least (nought or less where one is in the other).
        let (r, q) = (ca.radius().mm(), cb.radius().mm());
        let cos = z.dot(zc).abs();
        let out = |p: Point3, across: &Cylinder| {
            off(across, across.frame().origin(), p) - (r - q / cos).abs().max((r / cos - q).abs())
        };
        if self.slight
            && (over.iter()).any(|&h| off(cb, cb.frame().origin(), o + z * h) >= r.min(q))
        {
            return Ok(None);
        }
        let ends = over.map(|h| out(o + z * h, cb));
        if self.slight
            && (ends.iter().any(|x| x.abs() <= reach + slack) || ends.iter().all(|&x| x < 0.0))
        {
            return Ok(None);
        }
        // The ends' planes part by the axes' angle times the radius at the rims. A hair more than
        // the reach is past it only by the widest place, between the samples at eighths of a half
        // rim (a sixteenth of a half turn off one, at most): a rim is then read as lying in the
        // other's end, 1.004e-5 off it. No more is read in that band than before.
        let part = z.cross(zc).length() * r.max(q);
        if self.slight && part > reach && part * fmath::cos(core::f64::consts::PI / 16.0) <= reach {
            return Ok(None);
        }
        // Equal walls' section crosses itself at a node, along the axes' common normal. A seam
        // within the reach of it goes through it: one place, read as before (PF8411). Of steeper walls a
        // seam between the branches alone is read, so any within the reach of one there leaves the pair.
        let angle = z.cross(zc).length();
        let common = z.cross(zc) / angle;
        let near_node = if self.slight {
            reach + slack
        } else {
            4.0 * reach + (r.max(q) * slack / angle).sqrt()
        };
        let mut rims = Vec::new();
        let mut found = Vec::new();
        for (side, own, wall, other) in [(Side::A, &fa, ca, cb), (Side::B, &fb, cb, ca)] {
            let ids: BTreeSet<FaceId> = own.iter().map(|f| f.id()).collect();
            let mut seen = BTreeSet::new();
            for ed in own.iter().flat_map(|f| f.uses()).map(scx_brep::Use::edge) {
                if !seen.insert(ed.id()) {
                    continue;
                }
                let (line, interval) = match ed.shape() {
                    EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval,
                    } => (line, interval),
                    EdgeShape::Curve {
                        curve: Curve::Circle(c),
                        ..
                    } if self.slight && out(c.frame().origin(), other) > reach + slack => {
                        rims.push((side, ed.id()));
                        continue;
                    }
                    _ => continue,
                };
                if !smooth(ops.of(side), ed, &ids, &[]) {
                    continue;
                }
                // the line at the ends of the shared heights, or its own where the walls share none
                let ends = if self.slight {
                    let along = line.direction().dot(z);
                    over.map(|h| (h - (line.origin() - o).dot(z)) / along)
                } else {
                    [interval.min(), interval.max()]
                };
                // The line may start far off: its points, and the parameters stored on it, are then
                // coarser than the frames. That leaves a seam unread and lets none in: what is read is
                // asked with `slack` alone, and the pair is left where `haze` could change an answer.
                let haze = grain(line, [ends[0], ends[1], interval.min(), interval.max()]);
                if 2.0 * haze > reach {
                    return Ok(None);
                }
                let height = |t: f64| {
                    off(other, other.frame().origin(), line.point(t)) - other.radius().mm()
                };
                // The line's own turn along its wall moves both normals nearly alike, but for the radii.
                let turn = |t: f64| {
                    let p = line.point(t);
                    normal(wall, p).cross(normal(other, p)).length()
                };
                let part = reach * ((r.recip() - q.recip()).abs() + reach / (r * q));
                let bar = |t: f64| reach * (turn(t) + part).min(1.0) + slack;
                let clear = |t: f64| height(t).abs() > bar(t);
                let doubtful = |t: f64, by: f64| (height(t).abs() - bar(t)).abs() <= by;
                // PF9121: by the axes' common normal and within the reach of the other wall, with no place
                // of the wall within four reaches of the line on the other: no branch is near it.
                let between = |t: f64, slack: f64| {
                    let steep = turn(t) + 4.0 * reach * (r.recip() + q.recip());
                    height(t).abs() > 4.0 * reach * steep.min(1.0) + slack
                };
                let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
                let closest = nearest(line, other);
                let foot = closest.filter(|&t| lo < t && t < hi);
                let near = |t: f64, haze: f64| height(t).abs() <= reach + slack - haze;
                // read by the line's closest point, and only where rounding leaves no doubt of it
                let by = closest.map_or(0.5 * (lo + hi), |t| t.clamp(lo, hi));
                let dip = Dip::at(line, wall, other, by);
                let sure = |foot: Option<f64>, haze: f64| {
                    foot.filter(|&t| self.common && near(t, haze) && between(t, slack + haze))
                        .and_then(|_| dip.resolved(slack + haze, reach))
                };
                let parted = sure(foot, 0.0);
                if parted.is_some() && sure(foot, haze).is_none() {
                    return Ok(None);
                }
                let from = normal(wall, line.origin()).cross(common).length();
                let by_node = from * wall.radius().mm() <= near_node + haze;
                // The closest point by an end within its own move: whether it is between the ends is not
                // told, and must not decide how the seam is read.
                let speed = line.direction().length();
                let at_an_end = closest.filter(|t| {
                    let off = haze / angle + 2.0 * haze;
                    [lo, hi].iter().any(|end| (t - end).abs() * speed <= off)
                });
                let decides = |met: Met| !self.slight || by_node || matches!(met, Met::Nowhere);
                if sure(at_an_end, 0.0).is_some_and(decides) {
                    return Ok(None);
                }
                if parted.is_none() && by_node {
                    return Ok(None);
                }
                if !(parted.is_some() || self.slight) {
                    continue;
                }
                let comes_near = |haze: f64| ends.into_iter().chain(foot).any(|t| near(t, haze));
                if !comes_near(0.0) {
                    continue;
                }
                if !comes_near(haze) {
                    return Ok(None);
                }
                let met = match parted {
                    Some(Met::At(roots)) => Some(roots),
                    Some(Met::Nowhere) => {
                        if ends.into_iter().any(|t| doubtful(t, haze)) {
                            return Ok(None);
                        }
                        if ends.into_iter().all(clear) {
                            found.push((side, ed.id(), ed.ends().to_vec(), Vec::new()));
                        }
                        continue;
                    }
                    None => dip.roots(),
                };
                let Some(roots) = met else {
                    continue;
                };
                let Some(moved) = dip.strays(haze).filter(|m| 2.0 * m <= reach) else {
                    return Ok(None);
                };
                // The least by which a crossing and an end are surely two places, in their order: the
                // crossing may be `moved` off, and the end the line's rounding.
                let told = moved + haze;
                // An end that is not apart is the crossing the section runs to from there, where the
                // line stays by the section on the way (read at quarters of it): the first of the two
                // where it stays by it to both, and neither where it stays by it to neither.
                let runs = |end: f64, root: f64| {
                    [0.25, 0.5, 0.75]
                        .iter()
                        .all(|x| !clear(end + (root - end) * x))
                };
                // every place asked below, a crossing's own move along the lean counted
                let quarters = |end: f64| {
                    roots
                        .into_iter()
                        .flat_map(move |t| [0.25, 0.5, 0.75].map(|x| end + (t - end) * x))
                };
                let asked = [interval.min(), interval.max(), lo, hi].into_iter().chain(
                    [lo, hi]
                        .into_iter()
                        .filter(|&t| !clear(t))
                        .flat_map(quarters),
                );
                if asked.into_iter().any(|t| doubtful(t, haze + angle * moved)) {
                    return Ok(None);
                }
                // the section by the line all the way to both: the nearer is the end, where it is surely
                // the nearer
                let nearer = |end: f64| (roots[1] - end).abs() - (roots[0] - end).abs();
                if [lo, hi].into_iter().any(|end| {
                    !clear(end)
                        && roots.into_iter().all(|t| runs(end, t))
                        && nearer(end).abs() * speed <= 2.0 * told
                }) {
                    return Ok(None);
                }
                let at_end = [lo, hi].map(|end| {
                    if clear(end) {
                        return None;
                    }
                    match roots.map(|t| runs(end, t)) {
                        [true, false] => Some(0),
                        [false, true] => Some(1),
                        [true, true] => Some(usize::from(nearer(end) < 0.0)),
                        [false, false] => None,
                    }
                });
                if matches!(at_end, [Some(x), Some(y)] if x == y) {
                    continue;
                }
                let stops = [lo, hi, interval.min(), interval.max()];
                let on_a_stop = |t: f64| stops.iter().any(|s| (t - s).abs() * speed <= told);
                let kept = |i: usize| !at_end.contains(&Some(i));
                if roots
                    .into_iter()
                    .enumerate()
                    .any(|(i, t)| kept(i) && on_a_stop(t))
                {
                    return Ok(None);
                }
                let at: Vec<f64> = roots
                    .into_iter()
                    .enumerate()
                    .filter(|&(i, t)| {
                        lo.max(interval.min()) < t
                            && t < hi.min(interval.max())
                            && !at_end.contains(&Some(i))
                    })
                    .map(|(_, t)| t)
                    .collect();
                let [v0, v1] = ed.ends();
                let apart = [(v0, interval.min()), (v1, interval.max())]
                    .into_iter()
                    .filter_map(|(v, t)| clear(t).then_some(v))
                    .collect();
                if !at.is_empty() {
                    found.push((side, ed.id(), apart, at));
                }
            }
        }
        Ok((!found.is_empty()).then_some(([fa, fb], found, rims)))
    }
}

/// A line along a wall against a cylinder whose axis leans to that wall's: the square of its distance
/// from the cylinder's axis less the radius's, `a h^2 + 2 b h + c` at `h` along the wall's axis from
/// the parameter `by` of the line.
///
/// The line is read as the line of its wall beside it, the wall's radius out from its axis: the squares
/// of the two radii cancel then, and only the axes' and the radii's differences are left, small numbers
/// known to their own last digits. By the line's points themselves a rounding of the radius moves a
/// crossing by a node by up to 1e-4 along the seam, off the walls' section. The heights are from `by`,
/// not from the wall's origin: that may stand far down the axis, and the terms in its square would
/// swallow the difference of the radii.
struct Dip {
    a: f64,
    b: f64,
    c: f64,
    by: f64,
    /// The line's direction along the wall's axis.
    along: f64,
    /// The sine of the axes' angle, and the cylinder's radius.
    sine: f64,
    q: f64,
    /// The wall's radius, and how far its axis stands from the cylinder's at `by`.
    r: f64,
    apart: f64,
}

/// Where a line surely crosses a cylinder ([`Dip::resolved`]).
enum Met {
    Nowhere,
    At([f64; 2]),
}

impl Dip {
    fn at(l: &Line, own: &Cylinder, other: &Cylinder, by: f64) -> Self {
        let (o, z, r) = (
            own.frame().origin(),
            own.frame().z().as_vec(),
            own.radius().mm(),
        );
        let (oc, zc, q) = (
            other.frame().origin(),
            other.frame().z().as_vec(),
            other.radius().mm(),
        );
        let flat = |v: Vec3| v - zc * (v.dot(zc) / zc.dot(zc));
        let p = l.point(by);
        let o = o + z * (p - o).dot(z);
        let n = normal(own, p);
        let up = if z.dot(zc) < 0.0 { -zc } else { zc };
        // `|flat(o + z h + n r - oc)|^2 - q^2` in the height `h`, `n` being square to `z`
        let (u, v, k) = (flat(z), flat(o - oc), r * n.dot(up - z));
        Self {
            a: u.dot(u),
            b: u.dot(v) + r * u.dot(n),
            c: v.dot(v) + 2.0 * r * v.dot(n) + (r - q) * (r + q) - k * k,
            by,
            along: l.direction().dot(z),
            sine: z.cross(zc).length(),
            q,
            r,
            apart: v.length(),
        }
    }

    /// The two parameters of the line, in order, at which it crosses the cylinder; `None` where it
    /// does not cross it twice.
    fn roots(&self) -> Option<[f64; 2]> {
        let Self { a, b, c, .. } = *self;
        let root = (b * b - a * c).sqrt();
        let m = -(b + root.copysign(b));
        let [x, y] = [m / a, c / m].map(|h| self.by + h / self.along);
        (x.is_finite() && y.is_finite() && x != y).then_some([x.min(y), x.max(y)])
    }

    /// How far a crossing moves where the line's own points and parameters are off by `haze` and the
    /// walls stay ([`grain`]); `None` where the line may then not cross. The line is read on its wall:
    /// `haze` turns it round the axis by `haze / r`, and slides the places told on it.
    fn strays(&self, haze: f64) -> Option<f64> {
        let Self {
            a,
            b,
            c,
            sine,
            r,
            apart,
            ..
        } = *self;
        let (foot, off) = (b.abs() / a, haze / sine);
        let w = foot * foot - c / a;
        let e = off * (2.0 * foot + off) + 2.0 * haze * (apart / a + r);
        (w > e).then(|| off + e / (w.sqrt() + (w - e).sqrt()) + haze)
    }

    /// [`Self::roots`] where rounding moves neither by more than half of `reach` (two readings of one
    /// crossing are then one place), or [`Met::Nowhere`] where the line's closest point is outside the
    /// cylinder by more than it can. `None` where neither is sure.
    ///
    /// `slack` is how far the frames' rounding and the line's own ([`grain`]) move a point of the line,
    /// across the cylinder and along itself.
    fn resolved(&self, slack: f64, reach: f64) -> Option<Met> {
        let Self {
            a, b, c, sine, q, ..
        } = *self;
        // relative, of the direction square to the cylinder's axis; `a` moves by twice as much
        let turn = 8.0 * f64::EPSILON / sine;
        // of the closest point, and of the form there
        let off = (slack + turn * q) / sine;
        let least = c - b * b / a;
        let doubt = slack * (2.0 * q + slack) + off * (2.0 * b.abs() + a * off);
        if least > doubt {
            return Some(Met::Nowhere);
        }
        // The crossings stand `sqrt(w)` off the closest point. `w` less its doubt `e` has the root nearer
        // to it, which moves by `e / (sqrt(w) + sqrt(w - e))`: more than one the other way.
        let w = -least / a;
        let e = (doubt + 2.0 * turn * least.abs()) / (a * (1.0 - 2.0 * turn));
        if !(2.0 * turn < 1.0 && w > e) {
            return None;
        }
        // the closest point's place, the half between the two, and the stored parameter's own
        let moved = off + e / (w.sqrt() + (w - e).sqrt()) + slack;
        if 2.0 * moved <= reach {
            return self.roots().map(Met::At);
        }
        None
    }
}

/// How far rounding moves a point of the line `l` worked out at one of the parameters `ts` or between
/// them, and a point meant there by a parameter's being stored: an ulp of the largest parameter is a
/// length on the line, however near the point itself is.
fn grain(l: &Line, ts: [f64; 4]) -> f64 {
    let far = ts.into_iter().fold(0.0, |m: f64, t| m.max(t.abs()));
    gamma(8) * (size_of(&[l.origin()]) + l.direction().length() * far)
}

/// Whether the axes of `x` and `y`, not parallel, pass each other nearer than either radius.
fn by_the_normal(x: &Cylinder, y: &Cylinder) -> bool {
    let n = x.frame().z().as_vec().cross(y.frame().z().as_vec());
    let apart = (y.frame().origin() - x.frame().origin()).dot(n).abs() / n.length();
    apart < x.radius().mm().min(y.radius().mm())
}

/// The parameter at which the line `l` is nearest the axis of `c`; `None` along it.
fn nearest(l: &Line, c: &Cylinder) -> Option<f64> {
    let z = c.frame().z().as_vec();
    let square = |v: Vec3| v - z * v.dot(z);
    let (d, w) = (
        square(l.direction()),
        square(l.origin() - c.frame().origin()),
    );
    let t = -d.dot(w) / d.dot(d);
    t.is_finite().then_some(t)
}

/// The unit vector from the axis of `c` square to it through `p`.
fn normal(c: &Cylinder, p: Point3) -> Vec3 {
    let z = c.frame().z().as_vec();
    let d = p - c.frame().origin();
    let n = d - z * d.dot(z);
    n / n.length()
}

/// The point farthest from the origin of coordinates among the ends of the edges of `f`, a face
/// of each of `bodies`, and the origins of `walls`: where the rounding of copies is read.
fn farthest(walls: [&Cylinder; 2], f: [Face<'_>; 2], bodies: [&Brep; 2]) -> Point3 {
    let mut at = Point3::new(0.0, 0.0, 0.0);
    let ends = f.iter().zip(bodies).flat_map(|(f, b)| {
        f.uses()
            .flat_map(|u| u.edge().ends())
            .filter_map(|v| b.vertex(v))
            .map(Vertex::point)
    });
    for p in ends.chain(walls.iter().map(|c| c.frame().origin())) {
        if size_of(&[p]) > size_of(&[at]) {
            at = p;
        }
    }
    at
}

/// How far the straight edge `ed`, a line along a wall parallel to `across`, stands from the
/// wall `across`; `None` for any other edge.
fn seam_gap(ed: Edge<'_>, across: &Cylinder) -> Option<f64> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Line(_),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    let p = curve.point(interval.min());
    Some((off(across, across.frame().origin(), p) - across.radius().mm()).abs())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_surface::Torus;

    use super::*;

    /// Row `PF9974`: a seam 5e-8 under its crest leaning 4e-7 to its axis, over the height -10 to 10. It
    /// passes outside the other wall about its upper end and dips through it below: nowhere is that
    /// clearing the section, wherever the line's own origin is. Upright, 1e-6 outside and clear of the
    /// turn it is; upright at the turn it is a touch, and under it it cuts.
    #[test]
    fn a_seam_clears_a_wall_only_where_its_whole_line_is_outside_it() {
        let (o, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let wall = |at: Point3, z: Vec3, r: f64| {
            let frame = Frame::new(at, z, Vec3::X).unwrap();
            Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let own = wall(Point3::new(13.01, 0.0, 0.0), z, 12.0);
        let other = wall(o, Vec3::new(0.0, 1.0, 0.0), 25.0);
        let y = |h: f64| ((12.0 - h) * (12.0 + h)).sqrt();
        let ask = |x: f64, lean: f64, from: f64, y: f64| {
            let l = Line::new(
                Point3::new(x + lean * from, y, from),
                Vec3::new(lean, 0.0, 1.0),
            );
            let span = Extent1d::new(-10.0 - from, 10.0 - from).unwrap();
            generator_past(&own, (&l.unwrap(), span), (&other, None), 1e-5)
        };
        for from in [-10.0, 0.0, 10.0] {
            assert_eq!(ask(24.999_998, 4e-7, from, y(11.99)), None, "{from}");
            let past = 25.000_001_f64;
            assert_eq!(ask(past, 0.0, from, y(past - 13.01)), Some(SeamPast::Clear));
            assert_eq!(ask(25.0, 0.0, from, y(11.99)), None);
            let under = 24.999_f64;
            assert_eq!(
                ask(under, 0.0, from, y(under - 13.01)),
                Some(SeamPast::Cuts {
                    parted: true,
                    at: None,
                    shared: false,
                })
            );
        }
    }

    /// Row `PF9974`: two bars of 5 crossing square, turned in space 1e5 out, are stored with their axes 6.27e-12
    /// apart, a rounding of their places: the section's branches pass each other 1.58e-5 apart at each neck. A
    /// seam `y` beside the neck crosses each `sqrt(y^2 + 2 r d)` along itself, or `sqrt(y^2 - 2 r d)` on the bar that
    /// reaches past the other. Its line as stored says so only to 1e-5. Where the operation is given the two
    /// nodes instead, the seam crosses at `y` either way, and one through the node touches it.
    #[test]
    fn a_seam_far_out_is_read_from_the_axes_as_the_section_is() {
        let far = 1e5;
        let o = Point3::new(far, -0.7 * far, 0.3 * far);
        let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
        let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
        let y = z.cross(x);
        let bar = |axis: Vec3| {
            let frame = Frame::new(o - axis * 10.0, axis, y).unwrap();
            Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap()
        };
        let (a, b) = (bar(z), bar(x));
        let ask = |own: &Cylinder, other: &Cylinder, off: f64, necks: Necks| {
            let (f, a) = (own.frame(), off / 5.0);
            let out = f.x().as_vec() * fmath::cos(a) + f.y().as_vec() * fmath::sin(a);
            let l = Line::new(f.origin() + out * 5.0, f.z().as_vec()).unwrap();
            let span = Extent1d::new(0.0, 20.0).unwrap();
            generator_past(own, (&l, span), (other, Some(necks)), 1e-5)
        };
        let opened = 2.0 * 5.0 * 6.269_337e-12_f64;
        for (own, other, sign) in [(&a, &b, -1.0), (&b, &a, 1.0)] {
            for off in [0.0, 1.5e-5, 2e-5, 1e-4] {
                let past = off * off + sign * opened;
                let got = ask(own, other, off, Necks::Branches);
                if off < 1.7e-5 && sign < 0.0 {
                    // Within the reach of the generator where a branch turns back.
                    assert_eq!(got, None);
                    continue;
                }
                let Some(SeamPast::Cuts {
                    parted: true,
                    at: Some(at),
                    ..
                }) = got
                else {
                    panic!("{off} {sign}: {got:?}");
                };
                for (t, s) in at.into_iter().zip([-1.0, 1.0]) {
                    assert!(
                        (t - 10.0 - s * past.sqrt()).abs() < 2e-7,
                        "{off} {sign}: {at:?}"
                    );
                }
            }
            assert_eq!(ask(own, other, 0.0, Necks::Nodes), None);
            let got = ask(own, other, 1e-4, Necks::Nodes);
            let Some(SeamPast::Cuts { at: Some(at), .. }) = got else {
                panic!("{got:?}");
            };
            assert!(
                at.iter().all(|t| ((t - 10.0).abs() - 1e-4).abs() < 2e-7),
                "{at:?}"
            );
        }
    }

    /// Row `PF9974`: the same place, a bar of 5 and one 5e-10 thinner. A seam `y` beside the neck crosses the other
    /// wall at `sqrt(y^2 + 2 r g)` on the thin bar and `sqrt(y^2 - 2 r g)` on the thick one, `g` the gap of the walls
    /// there. A rounding of the coordinates moves that by more than the reach, one of the stored axes does not.
    #[test]
    fn a_seam_far_out_of_bars_nearly_of_one_size_is_read_from_the_axes_too() {
        let o = Point3::new(1e5, -7e4, 3e4);
        let x = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
        let z = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
        let y = z.cross(x);
        let (r, less) = (5.0, 5e-10);
        let bar = |axis: Vec3, r: f64| {
            let frame = Frame::new(o - axis * 10.0, axis, y).unwrap();
            Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
        };
        let (thick, thin) = (bar(z, r), bar(x, r - less));
        let apart = analytic::axes_apart(&thick, &thin).unwrap();
        assert!(apart.abs() < 1e-11, "{apart:e}");
        for (own, other, sign) in [(&thick, &thin, -1.0), (&thin, &thick, 1.0)] {
            for off in [0.0, 2e-5, 1.5e-4, 1e-3] {
                let f = own.frame();
                let (s, c) = fmath::sin_cos(off / r);
                let out = f.x().as_vec() * c + f.y().as_vec() * s;
                let from = f.origin() + out * own.radius().mm();
                let l = Line::new(from, f.z().as_vec()).unwrap();
                let span = Extent1d::new(0.0, 20.0).unwrap();
                let got = generator_past(own, (&l, span), (other, Some(Necks::Branches)), 1e-5);
                let past = off * off + sign * 2.0 * r * less;
                if past < 0.0 {
                    assert_eq!(got, Some(SeamPast::Clear), "{off}");
                    continue;
                }
                let Some(SeamPast::Cuts {
                    parted: true,
                    at: Some(at),
                    ..
                }) = got
                else {
                    panic!("{off} {sign}: {got:?}");
                };
                for (t, s) in at.into_iter().zip([-1.0, 1.0]) {
                    assert!(
                        (t - 10.0 - s * past.sqrt()).abs() < 2e-6,
                        "{off} {sign}: {at:?}"
                    );
                }
            }
        }
    }

    /// Row `PF9974`: bars of 10 m crossing square, their axes 8e-13 apart. A radius less that distance is the
    /// radius again in doubles, but it moves the crossings of a seam 0.00015 beside the neck from there to
    /// `sqrt(a^2 - 2 r d)`, 0.0000806, on the bar that reaches past the other, and to `sqrt(a^2 + 2 r d)`,
    /// 0.000196, on the other one. On either side, in either order, along the axes of space and turned.
    #[test]
    fn the_axes_distance_of_equal_bars_is_not_lost_in_their_radius() {
        let (r, d, a) = (10_000.0_f64, 8e-13_f64, 0.000_15_f64);
        let turned = Vec3::new(0.0, -5.0 / 13.0, 12.0 / 13.0);
        let level = Vec3::new(0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0);
        for (x, z) in [(Vec3::X, Vec3::new(0.0, 0.0, 1.0)), (level, turned)] {
            let (o, y) = (Point3::new(0.0, 0.0, 0.0), z.cross(x));
            let bar = |at: Point3, axis: Vec3| {
                let frame = Frame::new(at, axis, x).unwrap();
                Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
            };
            let (one, two) = (bar(o + x * d, z), bar(o, y));
            // A seam `a` across its wall, on the side `side` of it, whose line leans across by `lean`.
            let ask = |own: &Cylinder, other: &Cylinder, side: f64, a: f64, lean: f64| {
                let (at, axis) = (own.frame().origin(), own.frame().z().as_vec());
                let across = axis.cross(x);
                let from = at + x * (side * ((r - a) * (r + a)).sqrt()) + across * a;
                let l = Line::new(from, axis + across * lean).unwrap();
                let span = Extent1d::new(-1.0, 1.0).unwrap();
                let necks = Some(Necks::Branches);
                generator_past(own, (&l, span), (other, necks), 1e-5)
            };
            for (own, other, past) in [(&one, &two, d), (&two, &one, -d)] {
                for (side, a) in [(1.0, a), (1.0, -a), (-1.0, a), (-1.0, -a)] {
                    let got = ask(own, other, side, a, 0.0);
                    let Some(SeamPast::Cuts {
                        parted: true,
                        at: Some(at),
                        ..
                    }) = got
                    else {
                        panic!("{side} {a} {past}: {got:?}");
                    };
                    let want = (a * a - 2.0 * r * side * past).sqrt();
                    for (t, s) in at.into_iter().zip([-1.0, 1.0]) {
                        assert!(
                            (t - s * want).abs() < 1e-9,
                            "{side} {a} {past}: {at:?}, not {want}"
                        );
                    }
                }
                // Beside the generator where the branch turns back it is a touch.
                if past > 0.0 {
                    assert_eq!(ask(own, other, 1.0, 0.000_13, 0.0), None);
                }
            }
            // With the axes 1e-6 apart the branch turns back 0.14 across. A line 1.5e-5 past that crosses it, but
            // one that leans across by 2e-7 does so at places not known to the half of the reach.
            let (one, a) = (bar(o + x * 1e-6, z), 0.02_f64.sqrt() + 1.5e-5);
            assert!(ask(&one, &two, 1.0, a, 0.0).is_some());
            assert_eq!(ask(&one, &two, 1.0, a, 1e-7), None);
        }
    }

    /// Row `PF10092`: bars of 1 crossing square, their axes 2^-26 apart. The branches pass the seam at the neck
    /// `sqrt(d (2 - d))` either side of it. A line whose origin is 2^39 along the axis from there is the same
    /// segment, but its parameters go by 1.2e-4: no place of it is within half the reach of a crossing. Nor is one
    /// told of a line that leans 8e-5 across to either side of the neck: no uncertainty in how far across it stands
    /// shows in the crest's own slope, which is level, but off it the crossings move by 1.7e-5.
    #[test]
    fn a_crossing_no_stored_place_is_near_is_not_told() {
        let (d, reach) = (fmath::exp2(-26.0), 1e-5);
        let (y, z) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let bar = |x: f64, axis: Vec3| {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), axis, Vec3::X).unwrap();
            Cylinder::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap()
        };
        let (own, other) = (bar(-d, z), bar(0.0, y));
        let ask = |from: f64, lean: f64| {
            let l = Line::new(Point3::new(1.0 - d, 0.0, -from), z + y * lean).unwrap();
            let span = Extent1d::new(from - 1.0, from + 1.0).unwrap();
            generator_past(&own, (&l, span), (&other, Some(Necks::Branches)), reach)
        };
        let want = (d * (2.0 - d)).sqrt();
        for from in [0.0, 1024.0, fmath::exp2(24.0)] {
            let Some(SeamPast::Cuts {
                parted: true,
                at: Some(at),
                ..
            }) = ask(from, 0.0)
            else {
                panic!("{from}");
            };
            for (t, s) in at.into_iter().zip([-1.0, 1.0]) {
                assert!((t - from - s * want).abs() <= 0.5 * reach, "{from}: {at:?}");
            }
        }
        assert_eq!(ask(fmath::exp2(39.0), 0.0), None);
        assert_eq!(ask(0.0, 8e-5), None);
    }

    /// Row `PF9974`: bars of 2e-4 and 2.04e-4, 0.02 rad to each other, that touch at one neck and pass each other at the
    /// other. A generator of the thicker by the open neck stays 5.8e-6 outside the thin one. Read as the seam of two
    /// ellipses it would be cut there twice; over a thin bar 4e-4 long no ellipse is given, and the two
    /// are parallel to the tolerance ([`analytic::necks`]), so nothing is said of it, in either order. Over long bars they are given, and it is cut where it meets them.
    #[test]
    fn a_seam_by_an_open_neck_is_cut_only_where_the_section_is_given_two_nodes() {
        let (thin, thick, d) = (2e-4, 2.04e-4_f64, 4e-6 - 1e-10);
        let (s, c) = fmath::sin_cos(0.02);
        let wall = |o: Point3, z: Vec3, r: f64, h: f64| {
            let frame = Frame::new(o, z, Vec3::X).unwrap();
            let k = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let lo = k.from_step(Point2::new(0.0, -h));
            let hi = k.from_step(Point2::new(TAU, h));
            let on = scx_num::extent2d::Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
            (k, on)
        };
        let across = 3e-5;
        let up = ((thick - across) * (thick + across)).sqrt();
        let from = Point3::new(across * c, d + up, -across * s);
        let l = Line::new(from, Vec3::new(s, 0.0, c)).unwrap();
        let span = Extent1d::new(-0.01, 0.01).unwrap();
        let res = scx_num::units::Resolution::new(Length::from_mm(1e-5)).unwrap();
        for (h, given) in [(2e-4, false), (0.01, true)] {
            let (a, ae) = wall(Point3::ORIGIN, Vec3::Z, thin, h);
            let (b, be) = wall(Point3::new(0.0, d, 0.0), Vec3::new(s, 0.0, c), thick, 0.01);
            let on = [(Surface::Cylinder(a), ae), (Surface::Cylinder(b), be)];
            for [i, j] in [[0, 1], [1, 0]] {
                let ((x, xe), (y, ye)) = (&on[i], &on[j]);
                let (acc, places) = ([Accuracy::ZERO; 2], analytic::Places::AsStored);
                let necks =
                    analytic::necks(x, xe, y, ye, acc, res, places, || Ok::<_, ()>(())).unwrap();
                let got = generator_past(&b, (&l, span), (&a, necks), 1e-5);
                if !given {
                    assert_eq!((necks, got), (Some(Necks::Along), None));
                    continue;
                }
                let Some(SeamPast::Cuts { at: Some(at), .. }) = got else {
                    panic!("{necks:?} {got:?}");
                };
                let want = [-across * (1.0 + c) / s, across * (1.0 - c) / s];
                assert!(
                    at.iter().zip(want).all(|(t, w)| (t - w).abs() < 1e-9),
                    "{at:?}"
                );
            }
        }
    }

    /// Row `PF10947`: which seams the section crosses on both sides of a neck, for bars of radius 5 square to each other
    /// with their axes `d` apart. At the top the first bar's wall is inside the second's, and every seam of it meets
    /// both branches; underneath it is outside, and only a seam farther than `w = sqrt(2 r d)` from the neck meets the
    /// section. The second bar's the other way round.
    #[test]
    fn a_seam_is_crossed_on_both_sides_of_a_neck_or_not_at_all() {
        let r = 5.0_f64;
        for d in [1e-6, 1e-5] {
            let bar = |y: f64, axis: Vec3| {
                let frame = Frame::new(Point3::new(0.0, y, 0.0), axis, Vec3::Y).unwrap();
                Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap()
            };
            let (a, b) = (bar(0.0, Vec3::Z), bar(d, Vec3::X));
            let w = (2.0 * r * d).sqrt();
            for (own, other, at, inside_on_top) in [(&a, &b, 0.0, true), (&b, &a, d, false)] {
                for top in [true, false] {
                    for out in [-2.0, -1.1, -0.9, -0.5, 0.0, 0.5, 0.9, 1.1, 2.0] {
                        let across = out * w;
                        let up = ((r - across) * (r + across)).sqrt();
                        let height = at + if top { up } else { -up };
                        let (from, axis) = if inside_on_top {
                            (Point3::new(across, height, 0.0), Vec3::Z)
                        } else {
                            (Point3::new(0.0, height, across), Vec3::X)
                        };
                        let (l, span) = (Line::new(from, axis), Extent1d::new(-10.0, 10.0));
                        let necks = Some(Necks::Branches);
                        let got =
                            generator_past(own, (&l.unwrap(), span.unwrap()), (other, necks), 1e-5);
                        let cut = matches!(got, Some(SeamPast::Cuts { parted: true, .. }));
                        let want = top == inside_on_top || out.abs() > 1.0;
                        assert_eq!(cut, want, "{d:e}, {inside_on_top}, {top}, {out}: {got:?}");
                    }
                }
            }
        }
    }

    /// A round of tube radius 1 about a ring of radius 4, whose heights at `v` of 0, 1/4, 1/2 and
    /// 3/4 are 0, 1, 0 and -1, beside the wall of radius 5 or 3 that ends at its middle's level.
    #[test]
    fn a_round_leaves_its_rim_s_level_only_where_it_does_not_come_back() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::X).unwrap();
        let [one, four] = [1.0, 4.0].map(Length::from_mm);
        let ring = Surface::Torus(Torus::new(frame, four, one, Sense::Forward).unwrap());
        let leaves = |v: [f64; 2], r: f64, up: f64| {
            let own = Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
            let from = (Point3::new(0.0, 0.0, 0.0), z * up);
            leaves_level(&ring, v, &own, from, 1e-5, 1e-12)
        };
        for lift in [-1.0, 0.0, 1.0, 3.0] {
            let at = |lo: f64, hi: f64| [lo + lift, hi + lift];
            // the half lip, from either rim's wall, over the ring and under it
            for r in [5.0, 3.0] {
                assert!(!leaves(at(0.0, 0.5), r, 1.0), "{lift} {r}");
                assert!(!leaves(at(0.5, 1.0), r, -1.0), "{lift} {r}");
            }
            // it dips under the level before it rises, or falls back most of the way
            assert!(!leaves(at(-0.1, 0.25), 5.0, 1.0), "{lift}");
            assert!(!leaves(at(0.0, 0.5 - 1e-7), 5.0, 1.0), "{lift}");
            assert!(!leaves(at(0.0, 0.75), 5.0, 1.0), "{lift}");
            // a quarter leaves for good, on its own side and from its own rim alone
            assert!(leaves(at(0.0, 0.25), 5.0, 1.0), "{lift}");
            assert!(leaves(at(0.0, 0.4), 5.0, 1.0), "{lift}");
            assert!(leaves(at(0.25, 0.5), 3.0, 1.0), "{lift}");
            assert!(leaves(at(0.75, 1.0), 5.0, -1.0), "{lift}");
            assert!(!leaves(at(0.0, 0.25), 5.0, -1.0), "{lift}");
            assert!(!leaves(at(0.0, 0.25), 3.0, 1.0), "{lift}");
            assert!(!leaves(at(0.25, 0.5), 5.0, 1.0), "{lift}");
        }
    }
}
