// Written for solidcorex. Apache-2.0.
//! PF9753: a bar's wall given another radius where a flat gains or loses an end chord.
use super::*;
use scx_brep::VertexId;
use scx_brep::op::{NoTrace, Proofs, Settings};
use std::collections::{BTreeMap, BTreeSet};

/// A flat's distance from the axis at the low and at the high end of the bar.
type Lean = [f64; 2];

/// The plane at those distances from the Z axis towards `deg`, over z = -10 to 10.
fn plane(deg: f64, [lo, hi]: Lean) -> Surface {
    let t = deg.to_radians();
    let u = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.);
    let n = u - Vec3::Z * ((hi - lo) / 20.);
    let at = Point3::ORIGIN + u * (0.5 * (lo + hi));
    Surface::Plane(scx_surface::Plane::new(Frame::new(at, n, Vec3::Z).unwrap()))
}

/// A bar of radius 10, z = -10 to 10, its wall's chart starting at `seam` degrees, cut by `flats`.
/// The faces of the flats come in their order.
fn stock(seam: f64, flats: &[(f64, Lean)], cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let t = seam.to_radians();
    let x = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.);
    let at = Frame::new(Point3::new(0., 0., -10.), Vec3::Z, x).unwrap();
    let mut b = scx_make::cylinder(&at, mm(10.), mm(20.), cx).unwrap().body;
    for &(deg, lean) in flats {
        let tool = scx_boolean::Tool::Surface(&plane(deg, lean));
        let cut = scx_boolean::split(&b, &tool, cx).unwrap();
        b = cut.done.body.part(&cut.back, cx.doc).unwrap().0;
    }
    let ids = flats.iter().map(|&(deg, lean)| {
        let Surface::Plane(want) = plane(deg, lean) else {
            panic!()
        };
        let n = want.frame().z().as_vec();
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().cross(n).length() < 1e-9
                    && (p.frame().origin() - want.frame().origin()).dot(n).abs() < 1e-9)
            })
            .unwrap()
            .id()
    });
    let ids = ids.collect();
    (b, ids)
}

/// The plane for a flat at `deg`, facing the way the flat's own does.
fn turned_to(b: &Brep, flat: FaceId, deg: f64, lean: Lean) -> Surface {
    let (Surface::Plane(old), Surface::Plane(new)) =
        (b.face(flat).unwrap().surface(), plane(deg, lean))
    else {
        panic!()
    };
    let (n, at) = (new.frame().z().as_vec(), new.frame().origin());
    let side = old.frame().z().as_vec().dot(n).signum();
    Surface::Plane(scx_surface::Plane::new(
        Frame::new(at, n * side, Vec3::Z).unwrap(),
    ))
}

/// [`turned_to`] for a flat that stays at 90 degrees.
fn moved_to(b: &Brep, flat: FaceId, lean: Lean) -> Surface {
    turned_to(b, flat, 90., lean)
}

/// The volume of a bar of radius `r` less what `flats`, clear of each other, take off it: the
/// integral of the circular segment along the bar, which is 0 where the plane is past the wall.
fn volume(r: f64, flats: &[(f64, Lean)]) -> f64 {
    let segment = |d: f64| {
        let d = d.min(r);
        let h = ((r - d) * (r + d)).sqrt();
        r * r * scx_num::fmath::atan2(h, d) - d * h
    };
    let primitive = |d: f64| {
        let d = d.min(r);
        let h = ((r - d) * (r + d)).sqrt();
        r * r * (d * scx_num::fmath::atan2(h, d) - h) + h * h * h / 3.
    };
    let removed = flats.iter().map(|&(_, [lo, hi])| {
        if lo == hi {
            segment(lo)
        } else {
            (primitive(hi) - primitive(lo)) / (hi - lo)
        }
    });
    20. * (std::f64::consts::PI * r * r - removed.sum::<f64>())
}

/// `b` with every piece of its wall at radius `r`, and each flat of `to` on its plane there.
fn resized_with(b: &Brep, r: f64, to: &[(FaceId, Surface)], cx: &mut Cx<'_>) -> Done<Moved> {
    let mut ask: Vec<_> = b
        .faces()
        .filter_map(|f| {
            let Surface::Cylinder(c) = f.surface() else {
                return None;
            };
            let new = scx_surface::Cylinder::new(*c.frame(), mm(r), c.sense()).unwrap();
            Some((f.id(), Surface::Cylinder(new)))
        })
        .collect();
    ask.extend(to.iter().cloned());
    direct::replace_faces(b, &ask, cx).unwrap()
}

/// [`resized_with`] with one flat at `to` if one is given.
fn resized(b: &Brep, flat: FaceId, r: f64, to: Option<&Surface>, cx: &mut Cx<'_>) -> Done<Moved> {
    let to: Vec<_> = to.map(|s| (flat, s.clone())).into_iter().collect();
    resized_with(b, r, &to, cx)
}

fn both_modes(mut run: impl FnMut(&mut Cx<'_>)) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// The wall alone is resized. The flat stays on its plane and loses the chord at its shallow
/// end, touches that end, or gets the chord back.
#[test]
fn the_wall_alone_takes_a_leaning_flat_s_chord_or_gives_it_back() {
    both_modes(|cx| {
        for (lean, radii) in [
            ([9., 9.6], [9.7, 9.6, 9.4]),
            ([9., 10.], [10.4, 9.8, 9.2]),
            ([9., 10.7], [11., 10.7, 9.4]),
        ] {
            let flats = [(90., lean)];
            let (b, ids) = stock(0., &flats, cx);
            for r in radii {
                let out = resized(&b, ids[0], r, None, cx);
                let v = valid(&out.body, cx);
                assert!((v - volume(r, &flats)).abs() < 1e-6, "{lean:?} {r}: {v}");
                no_tool(&out.changes);
                // The flat asked for nothing: it keeps its name and its plane.
                let kept = out.changes.faces.kept(ids[0]);
                assert_eq!(kept.len(), 1, "{lean:?} {r}");
                assert_eq!(
                    out.body.face(kept[0]).unwrap().surface(),
                    b.face(ids[0]).unwrap().surface()
                );
            }
        }
    });
}

/// `PF10475`. Beside a much deeper flat the shallow one still loses its chord to a smaller wall:
/// the two are apart, but not along the sum of their normals.
#[test]
fn a_chord_goes_beside_a_much_deeper_flat() {
    both_modes(|cx| {
        let flats = [(90., [9.6, 9.9]), (0., [3., 3.])];
        let (b, ids) = stock(0., &flats, cx);
        for r in [9.8, 9.7] {
            let out = resized(&b, ids[0], r, None, cx);
            let v = valid(&out.body, cx);
            assert!((v - volume(r, &flats)).abs() < 1e-6, "{r}: {v}");
            no_tool(&out.changes);
            for &id in &ids {
                assert_eq!(out.changes.faces.kept(id).len(), 1, "{r}");
            }
        }
    });
}

/// A flat that leans before the edit loses either chord, wherever the wall's chart starts: on the
/// flat's side, beside its edge or away from it. Healing leaves a vertex on a rim there that must
/// not decide the edit.
#[test]
fn a_chord_goes_wherever_the_wall_s_seam_is() {
    both_modes(|cx| {
        for seam in [0., 64., 90., 200.] {
            for lean in [[9., 9.], [9., 9.6]] {
                let (b, ids) = stock(seam, &[(90., lean)], cx);
                for (r, to) in [(8.2, [8., 8.6]), (8.2, [9.4, 8.]), (9., [8., 9.])] {
                    let to_plane = moved_to(&b, ids[0], to);
                    let out = resized(&b, ids[0], r, Some(&to_plane), cx);
                    let v = valid(&out.body, cx);
                    let want = volume(r, &[(90., to)]);
                    assert!((v - want).abs() < 1e-6, "{seam} {lean:?} {r} {to:?}: {v}");
                    assert_eq!(out.changes.faces.kept(ids[0]).len(), 1);
                    flat_names(&b, ids[0], &out, &format!("{seam} {lean:?} {r} {to:?}"));
                }
            }
        }
    });
}

/// Beside a flat that keeps both chords only the other one is cut again. Both keep their names.
#[test]
fn one_flat_of_two_loses_its_chord() {
    both_modes(|cx| {
        let flats = [(90., [9., 9.6]), (180., [8.6, 8.6])];
        let (b, ids) = stock(0., &flats, cx);
        let out = resized(&b, ids[0], 9.3, None, cx);
        assert!((valid(&out.body, cx) - volume(9.3, &flats)).abs() < 1e-6);
        for id in ids {
            assert_eq!(out.changes.faces.kept(id).len(), 1);
        }
    });
}

/// A flat that leans by 1e-4 over the bar and is 1e-6 deep at one end has a chord 0.009 long there.
/// It is no contact: the plane leaves the wall 0.2 past the end, and the chord stays.
#[test]
fn a_shallow_chord_is_no_contact() {
    both_modes(|cx| {
        let flats = [(90., [9.4, 9.3999])];
        let (b, ids) = stock(0., &[(90., [9., 9.])], cx);
        let to = moved_to(&b, ids[0], flats[0].1);
        for r in [9.4 + 1e-6, 9.4 - 1e-6] {
            let out = resized(&b, ids[0], r, Some(&to), cx);
            assert!((valid(&out.body, cx) - volume(r, &flats)).abs() < 1e-6);
            let flat = out.changes.faces.kept(ids[0]);
            let uses = out.body.face(flat[0]).unwrap().uses().count();
            // Two chords and two sides, or one chord and the curve where the plane leaves the wall.
            assert_eq!(uses == 4, r > 9.4, "{r}: {uses}");
        }
    });
}

/// The rays from the axis, every half degree, that each piece of the wall has between it and an
/// end of the bar: the end (low, high), the edge, the piece and its rays.
type Arcs = Vec<(usize, EdgeId, FaceId, BTreeSet<u32>)>;

fn arcs(b: &Brep) -> Arcs {
    let at = |p: Point3| scx_num::fmath::atan2(p.y, p.x).to_degrees();
    let mut out = Vec::new();
    for f in b.faces() {
        if !matches!(f.surface(), Surface::Cylinder(_)) {
            continue;
        }
        for e in f.uses().map(scx_brep::Use::edge) {
            let level = |z: f64| {
                [e.start().point(), e.middle().unwrap(), e.end().point()]
                    .iter()
                    .all(|p| (p.z - z).abs() < 1e-9)
            };
            let Some(end) = [-10., 10.].into_iter().position(level) else {
                continue;
            };
            let (a, m, z) = (
                at(e.start().point()),
                at(e.middle().unwrap()),
                at(e.end().point()),
            );
            let on = |x: f64, from: f64| (x - from).rem_euclid(360.);
            let (from, angle) = if e.start().id() == e.end().id() {
                (a, 360.)
            } else if on(m, a) < on(z, a) {
                (a, on(z, a))
            } else {
                (z, on(a, z))
            };
            let rays = (0..720).filter(|&k| on(f64::from(k) * 0.5 + 0.13, from) < angle);
            out.push((end, e.id(), f.id(), rays.collect()));
        }
    }
    out
}

/// Every piece of the wall, and every edge of its rims, leads to the pieces it has rays in common
/// with and to no other. Returns the most pieces that one leads to.
fn own_names(b: &Brep, out: &Done<Moved>, what: &str) -> usize {
    let (old, new) = (arcs(b), arcs(&out.body));
    let mut most = 0;
    let mut walls: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for (end, edge, wall, rays) in &old {
        let mine = new
            .iter()
            .filter(|n| n.0 == *end && n.3.intersection(rays).count() > 1);
        let (mut edges, wall) = (BTreeSet::new(), walls.entry(*wall).or_default());
        for (_, e, w, _) in mine {
            edges.insert(*e);
            wall.insert(*w);
        }
        let kept: BTreeSet<_> = out.changes.edges.kept(*edge).into_iter().collect();
        assert_eq!(kept, edges, "{what}: {edge:?}");
        most = most.max(kept.len());
    }
    for (wall, pieces) in walls {
        let kept: BTreeSet<_> = out.changes.faces.kept(wall).into_iter().collect();
        assert_eq!(kept, pieces, "{what}: {wall:?}");
        most = most.max(kept.len());
    }
    most
}

/// The edges of the first flat, at 90 degrees, lead to those of the new one: a chord to the chord
/// at the same end, and a side to the side with the same sign of x. Returns how many lead on.
fn flat_names(b: &Brep, flat: FaceId, out: &Done<Moved>, what: &str) -> usize {
    // Low end, high end, x < 0, x > 0.
    let place = |e: scx_brep::Edge<'_>| {
        let at = [e.start().point(), e.middle().unwrap(), e.end().point()];
        let level = |z: f64| at.iter().all(|p| (p.z - z).abs() < 1e-9);
        let side = !level(-10.) && !level(10.);
        [
            level(-10.),
            level(10.),
            side && at.iter().any(|p| p.x < -0.1),
            side && at.iter().any(|p| p.x > 0.1),
        ]
    };
    let [cut] = out.changes.faces.kept(flat)[..] else {
        panic!("{what}")
    };
    let edges = |b: &Brep, f| -> BTreeMap<EdgeId, [bool; 4]> {
        let uses = b.face(f).unwrap().uses().map(scx_brep::Use::edge);
        uses.map(|e| (e.id(), place(e))).collect()
    };
    let new = edges(&out.body, cut);
    let mut on = 0;
    for (old, at) in edges(b, flat) {
        let meets = |to: &[bool; 4]| at.iter().zip(to).any(|(a, b)| *a && *b);
        let want: BTreeSet<_> = new.iter().filter(|n| meets(n.1)).map(|n| *n.0).collect();
        let kept: BTreeSet<_> = out.changes.edges.kept(old).into_iter().collect();
        assert_eq!(kept, want, "{what}: {old:?} {at:?}");
        on += usize::from(!kept.is_empty());
    }
    let new = corners(&out.body, cut);
    let point = |high: bool| point(&out.body, cut, high);
    for (old, at) in corners(b, flat) {
        let same = new.iter().filter(|n| n.1 == at).map(|n| n.0);
        let want: Vec<_> = same.chain(point(at[0])).collect();
        assert_eq!(
            out.changes.vertices.kept(old),
            want,
            "{what}: {old:?} {at:?}"
        );
    }
    on
}

/// The corners of a flat at 90 degrees with a chord: whether at the high end, and with x > 0. A
/// vertex where the flat only touches an end is none.
fn corners(b: &Brep, flat: FaceId) -> Vec<(VertexId, [bool; 2])> {
    let on = b.face(flat).unwrap().uses().map(scx_brep::Use::start);
    on.filter(|v| (v.point().z.abs() - 10.).abs() < 1e-9 && v.point().x.abs() > 0.1)
        .map(|v| (v.id(), [v.point().z > 0., v.point().x > 0.]))
        .collect()
}

/// The vertex where a flat at 90 degrees only touches an end.
fn point(b: &Brep, flat: FaceId, high: bool) -> Option<VertexId> {
    let z = if high { 10. } else { -10. };
    let mut on = b.face(flat).unwrap().uses().map(scx_brep::Use::start);
    on.find(|v| (v.point().z - z).abs() < 1e-9 && v.point().x.abs() < 0.1)
        .map(scx_brep::Vertex::id)
}

/// A corner keeps its name where its chord stays, on either hand. Both corners of a chord that
/// shrinks to a point go there, those of one that goes past the end go with it, and those of one
/// that comes back are new, out of a point too.
#[test]
fn a_corner_keeps_its_name_with_its_chord() {
    both_modes(|cx| {
        for second in [None, Some((180., [8.6, 8.6]))] {
            for (first, r, to, at_low) in [
                ([9., 9.], 9.4, [8.6, 9.4], [true, false]),
                ([9., 9.], 9.4, [9.4, 8.6], [false, true]),
                ([9., 9.6], 9.4, [8.6, 9.8], [true, false]),
                ([9., 10.7], 10.4, [9., 10.], [true, false]),
                ([10., 9.], 10.4, [9., 9.], [false, true]),
                ([9., 9.], 9.4, [8.6, 9.8], [true, false]),
            ] {
                let what = format!("{second:?} {first:?} {r} {to:?}");
                let flats: Vec<_> = [(90., first)].into_iter().chain(second).collect();
                let (b, ids) = stock(0., &flats, cx);
                let to_plane = moved_to(&b, ids[0], to);
                let out = resized(&b, ids[0], r, Some(&to_plane), cx);
                valid(&out.body, cx);
                flat_names(&b, ids[0], &out, &what);
                let old = corners(&b, ids[0]);
                let new = corners(&out.body, out.changes.faces.kept(ids[0])[0]);
                for high in [false, true] {
                    for right in [false, true] {
                        let on = |list: &[(VertexId, [bool; 2])]| {
                            list.iter().find(|c| c.1 == [high, right]).map(|c| c.0)
                        };
                        let named: Vec<_> = old
                            .iter()
                            .filter(|c| {
                                on(&new)
                                    .is_some_and(|n| out.changes.vertices.kept(c.0).contains(&n))
                            })
                            .map(|c| c.0)
                            .collect();
                        let stays = at_low[usize::from(high)];
                        assert_eq!(
                            named,
                            on(&old).filter(|_| stays).into_iter().collect::<Vec<_>>(),
                            "{what} {high} {right}"
                        );
                        assert_eq!(named.len(), usize::from(stays), "{what} {high} {right}");
                    }
                }
            }
        }
    });
}

/// Beside a second flat the wall is in two pieces. Where the first flat comes to touch an end they
/// meet in a point, and where it loses that chord they are one piece. Each old piece and each edge
/// of its rims leads to its own new one, so a pick on one side of the flat stays on that side.
#[test]
fn each_side_of_the_flat_keeps_its_own_name() {
    both_modes(|cx| {
        for seam in [0., 90., 135.] {
            for (deg, first) in [(180., [9., 9.]), (270., [9., 9.6]), (180., [9., 10.])] {
                let (b, ids) = stock(seam, &[(90., first), (deg, [8.6, 8.6])], cx);
                for (r, to) in [(9.4, [8.6, 9.4]), (9.4, [9.4, 8.6]), (9.4, [8.6, 9.8])] {
                    let what = format!("{seam} {deg} {first:?} {to:?}");
                    let to_plane = moved_to(&b, ids[0], to);
                    let out = resized(&b, ids[0], r, Some(&to_plane), cx);
                    let want = volume(r, &[(90., to), (deg, [8.6, 8.6])]);
                    assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{what}");
                    assert_eq!(own_names(&b, &out, &what), 1, "{what}");
                    // The chord that goes has no name to give.
                    let chords = if first[1] < 10. { 2 } else { 1 };
                    let left = usize::from(chords == 2 || to[0] < r);
                    assert_eq!(flat_names(&b, ids[0], &out, &what), 2 + left, "{what}");
                    for id in &ids {
                        assert_eq!(out.changes.faces.kept(*id).len(), 1, "{what}");
                    }
                }
            }
        }
    });
}

/// The rim on one side of the flat, picked before the resize, is rounded after it: that side alone.
#[test]
fn a_rim_picked_before_the_resize_is_rounded_on_its_side_alone() {
    both_modes(|cx| {
        let (b, ids) = stock(0., &[(90., [9., 9.]), (180., [8.6, 8.6])], cx);
        let to = moved_to(&b, ids[0], [8.6, 9.4]);
        let out = resized(&b, ids[0], 9.4, Some(&to), cx);
        let before = valid(&out.body, cx);
        for (_, edge, _, _) in arcs(&b).into_iter().filter(|a| a.0 == 0) {
            let picked = out.changes.edges.kept(edge);
            assert_eq!(picked.len(), 1);
            let ask = BlendAsk {
                edges: picked.clone(),
                size: Size::Radius(mm(0.2)),
                section: Section::Circle,
            };
            let round = scx_blend::blend(&out.body, &[ask], cx).unwrap().done;
            let made: Vec<_> = round
                .body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Torus(_)))
                .collect();
            assert_eq!(made.len(), 1);
            // The corner taken off a square rim: (1 - pi/4) s^2 along the arc.
            let angle = |a: &BTreeSet<u32>| f64::from(u32::try_from(a.len()).unwrap()) * 0.5;
            let own = arcs(&out.body)
                .into_iter()
                .find(|n| n.1 == picked[0])
                .unwrap();
            let gone = (1. - std::f64::consts::FRAC_PI_4) * 0.04 * 9.4 * angle(&own.3).to_radians();
            let took = before - valid(&round.body, cx);
            assert!((took / gone - 1.).abs() < 0.05, "{took} for {gone}");
        }
    });
}

/// A flat turned about the axis past its own old edge leaves one new piece on both old ones. That
/// one has both names, and the old piece the flat now stands in leads to both new ones.
#[test]
fn a_piece_on_both_old_ones_has_both_names() {
    both_modes(|cx| {
        let (b, ids) = stock(0., &[(90., [9., 9.]), (270., [8.6, 8.6])], cx);
        let to = turned_to(&b, ids[0], 130., [8.6, 9.4]);
        let out = resized(&b, ids[0], 9.4, Some(&to), cx);
        let want = volume(9.4, &[(130., [8.6, 9.4]), (270., [8.6, 8.6])]);
        assert!((valid(&out.body, cx) - want).abs() < 1e-6);
        assert_eq!(own_names(&b, &out, "turned"), 2);
    });
}

/// The edge of the low rim at `deg` degrees.
fn low_rim(b: &Brep, deg: u32) -> EdgeId {
    let at = |a: &&(usize, EdgeId, FaceId, BTreeSet<u32>)| a.0 == 0 && a.3.contains(&(2 * deg));
    arcs(b).iter().find(at).unwrap().1
}

/// A flat turns by 30 degrees, onto the short rim between it and another. The rim lies wholly under
/// its new place, 5 degrees from what is left of the wall on either side. It is the rim between the
/// same two flats that it leads to, wherever the wall's chart starts, and never both.
#[test]
fn a_rim_under_the_moved_flat_goes_by_the_flats_beside_it() {
    let deep = |r: f64, half: f64| r * scx_num::fmath::cos(half.to_radians());
    both_modes(|cx| {
        for seam in [0., 5., 180.] {
            let what = format!("seam {seam}");
            // The old rims are at -5 to 5 and 55 to 305 degrees, the new at 10 to 14.6 and 45.4 to 350.
            let (d, e) = (deep(10., 25.), deep(9.4, 10.));
            let (b, ids) = stock(seam, &[(-30., [d, d]), (30., [d, d])], cx);
            let to = turned_to(&b, ids[0], 0., [e, 9.4]);
            let out = resized(&b, ids[0], 9.4, Some(&to), cx);
            let want = volume(9.4, &[(0., [e, 9.4]), (30., [d, d])]);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{what}");
            let new = low_rim(&out.body, 12);
            for old in [357, 3].map(|deg| low_rim(&b, deg)) {
                assert_eq!(out.changes.edges.kept(old), [new], "{what}");
            }

            // The other way about: the new rim at -5 to 5.3 lies under the old flat, whose rims
            // are at 10 to 10.9 and 49.1 to 350.
            let (e, d) = (deep(10., 10.), deep(10.4, 25.));
            let (b, ids) = stock(seam, &[(0., [e, e]), (30., [9.45, 9.45])], cx);
            let to = turned_to(&b, ids[0], -30., [d, 10.4]);
            let out = resized(&b, ids[0], 10.4, Some(&to), cx);
            let want = volume(10.4, &[(-30., [d, 10.4]), (30., [9.45, 9.45])]);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{what}");
            for new in [357, 3].map(|deg| low_rim(&out.body, deg)) {
                let from = |deg| out.changes.edges.kept(low_rim(&b, deg)).contains(&new);
                assert!(from(10), "{what}");
                assert!(!from(100) && !from(300), "{what}");
            }
        }
    });
}

/// A third flat comes to stand over the short rim between two others. Both rims left there have a
/// flat in common with it and it lies on neither: it is gone, and leads to none of them. At the
/// other end, which the third flat does not reach, it goes on.
#[test]
fn a_rim_with_two_places_to_go_goes_to_neither() {
    let d = 10. * scx_num::fmath::cos(25_f64.to_radians());
    let e = 9.4 * scx_num::fmath::cos(10_f64.to_radians());
    both_modes(|cx| {
        for seam in [0., 5., 180.] {
            let own = [(-30., [d, d]), (30., [d, d])];
            let (b, ids) = stock(seam, &[own[0], own[1], (80., [9.6, 9.6])], cx);
            let to = turned_to(&b, ids[2], 0., [e, 9.8]);
            let out = resized(&b, ids[2], 9.4, Some(&to), cx);
            let want = volume(9.4, &[own[0], own[1], (0., [e, 9.8])]);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{seam}");
            for (end, edge, _, rays) in arcs(&b) {
                // Beside 0 degrees, on either side.
                if rays.contains(&5) || rays.contains(&714) {
                    let kept = out.changes.edges.kept(edge);
                    assert_eq!(kept.is_empty(), end == 0, "{seam} {end} {kept:?}");
                }
            }
        }
    });
}

/// The same with flats that reach the low end alone, so that the wall keeps its seam, a twentieth of
/// a degree inside the rim between two of them. The old edge there is too short to share an arc with
/// a new one. The third flat comes to stand at 0 to 10 degrees from end to end: the short edge goes
/// on where its rim does, on the low side, and does not lead across that flat.
#[test]
fn a_short_edge_at_the_seam_stays_on_its_side() {
    let d = 10. * scx_num::fmath::cos(25_f64.to_radians());
    let e = 9.4 * scx_num::fmath::cos(5_f64.to_radians());
    both_modes(|cx| {
        for seam in [-4.95, -4.7] {
            let own = [(-30., [d, 10.7]), (30., [d, 10.7])];
            let (b, ids) = stock(seam, &[own[0], own[1], (80., [9.6, 10.7])], cx);
            let to = turned_to(&b, ids[2], 5., [e, 9.3]);
            let out = resized(&b, ids[2], 9.4, Some(&to), cx);
            let want = volume(9.4, &[own[0], own[1], (5., [e, 9.3])]);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6, "{seam}");
            let short: Vec<_> = arcs(&b)
                .into_iter()
                .filter(|a| a.0 == 0 && a.3.len() < 2)
                .map(|a| a.1)
                .collect();
            assert_eq!(short.len(), 1, "{seam}");
            let kept = out.changes.edges.kept(short[0]);
            assert!(kept.contains(&low_rim(&out.body, 352)), "{seam} {kept:?}");
            if seam < -4.9 {
                assert_eq!(kept.len(), 1, "{kept:?}");
            }
        }
    });
}
