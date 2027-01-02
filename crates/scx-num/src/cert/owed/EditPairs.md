A control-net edit (rows PF5257 and PF6870, `scx_local::move_face_cvs` and the rest, `cvs/rest.rs`, in
every mode) asks the check of its result, a solid or a sheet, whether a face it moved passes through another or folds over itself; where a
question about a moved face, or whether a planar face's loops bounded a region before, is not settled,
the body stands and owes the question here.

A direct edit's gate (row PF6377, `scx_offset::direct`'s local edit, in every mode) asks whether two
faces of the edited body pass through each other, for the pairs with a face the edit touched. A pair
its certified search leaves open for the geometry (a touch at the allowance, a tangency, an
intersection the intersector refuses, or the search's own limit on its pieces or on one pair's work
reached) does not refuse the edit: no crossing was found and none is ruled out, so the body stands and
owes the pair as a whole, on no edge's record. A crossing found refuses in every mode. The caller's work limit is never owed
here: a pair it cuts short ends the edit as exhausted, and more work asks it again. The pin's
`refuse_unsound` passes such a body on its sampled reading of the same pairs; Prove is pending and
returns the same body with the same warning.
The gate of every other offset, shell and thickened sheet (row PF8936, `scx_offset`'s
`join::check_pairs`, in every mode) owes it for a pair of the result's faces whose intersection the
intersector refused, or that leaves a shared edge with bends that tie: the body stands and says so
(before, it stood and said nothing). There a pair the search itself leaves open is still refused
(`offset_faces_undecided`), as is a crossing found.
A groove's chamfer (row PF7435, `scx_blend`'s `groove_tip::host`, in every mode) owes it for a torus
slit whose walls' bisector does not mirror the torus: its two chamfered parts are united and no pair of
the result is asked. The search leaves the torus against a bevel open on many such slits.
Owed: the crossing search of `scx_check::faces_cross` settled on every pair of the edited body with a
face the edit touched, after which the edit is proved to have added no crossing.
