// Written for solidcorex. Apache-2.0.
//! Blends that stand on blends (#398): a chamfer that stops on a round that stands on
//! another chamfer. The walls below them move; every size stays.
use super::bar::in_both;
use super::*;
use scx_blend::Chamfer;

/// A block with its corner at the origin of `at`, 20 mm each way, and the faces followed on it.
struct Part {
    b: Brep,
    ids: Vec<FaceId>,
}

/// The places in [`Part::ids`] of the block's own faces.
const X: usize = 0;
const Y: usize = 1;
const TOP: usize = 2;

fn dir(at: &Frame, p: [f64; 3]) -> Vec3 {
    at.x().as_vec() * p[0] + at.y().as_vec() * p[1] + at.z().as_vec() * p[2]
}

impl Part {
    fn new(at: &Frame, cx: &mut Cx<'_>) -> Self {
        let b = scx_make::block(at, [mm(20.); 3], cx).unwrap().body;
        let face = |n: [f64; 3], h: f64| {
            let (n, p) = (dir(at, n), at.origin() + dir(at, n) * h);
            b.faces()
                .find(|f| {
                    let Surface::Plane(s) = f.surface() else {
                        return false;
                    };
                    let z = s.frame().z().as_vec();
                    z.dot(n).abs() > 0.99 && (p - s.frame().origin()).dot(n).abs() < 1e-7
                })
                .unwrap()
                .id()
        };
        let ids = vec![
            face([1., 0., 0.], 0.),
            face([0., 1., 0.], 0.),
            face([0., 0., 1.], 20.),
        ];
        Self { b, ids }
    }

    fn edge(&self, i: usize, j: usize) -> EdgeId {
        let (f, g) = (*self.ids.get(i).unwrap(), *self.ids.get(j).unwrap());
        let on = |e: &scx_brep::Edge<'_>, f| e.fins().any(|n| n.face == f);
        let mut all = self.b.edges().filter(|e| on(e, f) && on(e, g));
        let e = all.next().unwrap().id();
        assert!(all.next().is_none());
        e
    }

    /// Blends the edge between two of the faces followed; the new face is followed too.
    fn put(&mut self, i: usize, j: usize, size: Size, cx: &mut Cx<'_>) -> usize {
        let section = if matches!(size, Size::Radius(_)) {
            Section::Circle
        } else {
            Section::Chord
        };
        let ask = BlendAsk {
            edges: vec![self.edge(i, j)],
            size,
            section,
        };
        let made = scx_blend::blend(&self.b, &[ask], cx).unwrap();
        for id in &mut self.ids {
            *id = *made.done.changes.faces.kept(*id).first().unwrap();
        }
        self.ids.push(made.made.first().unwrap().face());
        self.b = made.done.body;
        self.ids.len() - 1
    }
}

fn bevel(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// A 4 mm chamfer, a 1 mm round between the next wall and that chamfer, and a chamfer of `d`
/// that stops on the round. Gives the two chamfers.
fn chained(at: &Frame, d: f64, cx: &mut Cx<'_>) -> (Part, [usize; 2]) {
    let mut p = Part::new(at, cx);
    let first = p.put(X, TOP, bevel(4.), cx);
    p.put(Y, first, Size::Radius(mm(1.)), cx);
    let last = p.put(Y, TOP, bevel(d), cx);
    (p, [first, last])
}

fn tilted() -> Frame {
    let z = Vec3::new(0.3, -0.5, 0.7);
    Frame::new(
        Point3::new(317.123, -211.77, 95.31),
        z,
        Vec3::new(0.7, 0.42, 0.),
    )
    .unwrap()
}

/// The walls go out by `a` and `b`. Every blend runs on with the size it has, so the first
/// wall adds the section across the last chamfer, `400 - d d / 2`, and then the second one the
/// section across the 4 mm chamfer on a block `20 + a` long. It is the same
/// for either order of the picks and of the names, and wherever the block stands.
#[test]
fn a_chamfer_on_a_round_on_a_chamfer_keeps_its_size_in_every_order() {
    in_both(|cx| {
        for at in [Frame::WORLD, tilted()] {
            for d in [0.5, 1., 2.] {
                let (part, [first, last]) = chained(&at, d, cx);
                let before = valid(&part.b, cx);
                for (a, b) in [(0.1, 0.1), (-0.45, 0.3)] {
                    let want =
                        before + a * (400. - d * d / 2.) + b * ((20. + a) * 20. - 4. * 4. / 2.);
                    let by = dir(&at, [-a, -b, 0.]);
                    for picks in [[X, Y], [Y, X]] {
                        let picks = picks.map(|i| part.ids[i]);
                        // The names are read into one order, so not a bit may turn on theirs.
                        let volumes = [[first, last], [last, first]].map(|named| {
                            let named = named.map(|i| part.ids[i]);
                            let out = direct::prepare_with_chamfers(&part.b, &picks, &named, cx)
                                .unwrap()
                                .apply(Motion::Translate(by), cx)
                                .unwrap();
                            no_tool(&out.changes);
                            assert_eq!(out.body.faces().len(), part.b.faces().len());
                            assert_eq!(out.body.edges().len(), part.b.edges().len());
                            for f in &part.ids {
                                assert_eq!(out.changes.faces.kept(*f).len(), 1);
                            }
                            valid(&out.body, cx)
                        });
                        let [volume, other] = volumes;
                        assert!((volume - want).abs() < 1e-6, "{d} {a} {b}: {volume} {want}");
                        assert_eq!(volume.to_bits(), other.to_bits());
                    }
                }
            }
        }
    });
}
