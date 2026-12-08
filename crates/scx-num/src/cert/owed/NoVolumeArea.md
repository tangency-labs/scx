A closed sheet refused as enclosing no volume (`scx_mass::solid_sign`, row PF2313; the pin has
no such refusal, it builds the zero-volume body): the volume enclosure is proved inside
`+-zone x area / 6`, but the shell's area there is the adaptive integral's estimate less its error
estimate (relative 1e-3), not a certified bound. A decided sign is never refused. Owed: a
certified area lower bound from scx-mass (an area enclosure's low end), so the refusal fires
only where `|volume| <= zone x area / 6` is proved.
