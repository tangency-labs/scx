Where two tools' cuts on one face meet in `scx_boolean::split_faces` (the ops ledger's
`split::cut_face` remainder; the pin's `merge_curves_on_surface`, which classifies each curve
against the face's others with `global_curve_intersect`), for a pair with a curve other
than a line or a circle met in space by `scx_curve::Curve::meetings`: points found by its
search where neither `Curve::proved_places`, `Curve::one_run` nor `Curve::one_touch` proves
them to be all, as where two NURBS sections touch. Owed: every meeting of the two cuts
enclosed (a touch of two general curves proved alone in its place), so no other is missed.

Also owed by `law_corner::passes` (row PF13656): that a round face's two end curves do not pass each
other. Their order is read at and between the meetings `scx_curve::Curve::meetings` finds, which are
not proved to be all where the curves touch, cross at a small angle or run together, or are of a kind
the search does not take. Owed there: every meeting of the two end curves enclosed, and their order at it.
