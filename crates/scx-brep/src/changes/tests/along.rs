// Written for solidcorex. Apache-2.0.
//! What a new face comes from, where it was made along an edge that came of a face it lies on.

use super::*;

const TOOL: Operand = Operand::from_raw(1);

/// A face with no loops, from `origin`.
fn face(d: &mut Draft, shell: ShellId, origin: Origin) -> FaceId {
    let f = d
        .add_face(FaceRecord::new(plane(0.0), [shell, shell], Vec::new()))
        .unwrap();
    d.derive(f, origin).unwrap();
    f
}

/// A face made along an edge that ran on over a piece lying on a wall, or along such a piece alone,
/// is no piece of the wall: in one edit, over two, and as a tool's.
#[test]
fn a_face_made_along_an_edge_is_no_piece_of_the_wall_the_edge_lies_on() {
    let (mut s, _) = edit_of(2);
    let (wall, e) = (s.faces[0], s.bottom[0]);
    let ends = s.draft.edge(e).unwrap().ends();
    let [on, alone] = [0; 2].map(|_| segment(&mut s.draft, ends));
    for n in [on, alone] {
        s.draft.derive(n, Origin::Face(wall)).unwrap();
    }
    s.draft.merge_edge(on, e).unwrap();
    let along = |d: &mut Draft| [e, alone].map(|x| face(d, s.shell, Origin::Edge(x)));

    let mut once = s.draft.clone();
    let made_once = along(&mut once);
    let (_, once) = done(once);
    let (body, first) = done(s.draft.clone());
    let mut d = body.edit();
    let made = along(&mut d);
    let (after, next) = done(d);
    let two = first.clone().then(next, &after, |o| o);
    for (c, [f, g]) in [(&once, made_once), (&two, made)] {
        assert_eq!(c.faces.origins(f).unwrap().as_slice(), [Origin::Edge(e)]);
        assert_eq!(c.faces.origins(g).unwrap().as_slice(), [Origin::Free]);
        assert_eq!(c.faces.kept(wall), [wall]);
    }

    let (s, before) = edit_of(2);
    let mut d = before.edit();
    let made = [e, alone].map(|x| face(&mut d, s.shell, Origin::Operand(TOOL, x.into())));
    let (after, boolean) = done(d);
    let k = Operand::from_raw(7);
    let joined = Changes::default().join(&first, boolean, &after, k);
    let of = |f| joined.faces.origins(f).unwrap().as_slice().to_vec();
    let along_e = vec![Origin::Operand(k, e.into())];
    assert_eq!(made.map(of), [along_e, vec![Origin::Free]]);
}
