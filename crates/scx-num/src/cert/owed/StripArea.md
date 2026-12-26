The error stated for a face's area is an estimate where the face is closed onto an edge that stands off
its trim and its surface is not proved to turn by half a radian at most in the gap (row `PF7143`,
`scx-mass`'s `closure::area_off`): the whole width of the gap is stated there, and a surface folded
back over within it has more area than that. The value is the same with or without the debt. It stands on the measure
([`Mass::area_owed`]), not on the body. The pin states no error of an area.
Twin: scx-mass::face::tests::a_strip_the_surface_folds_in_has_no_area_bound
Owed: a bound of the surface's own area between the trim and the edge where it may turn by more, or the gap closed (row `PF8523`).
