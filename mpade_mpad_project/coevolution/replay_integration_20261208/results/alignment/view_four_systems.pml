# Run from this alignment directory. CA-only structural comparison.
reinitialize
load ../structure/MpaD_CA.pdb, MpaD
load TamI_in_MpaD_frame_CA.pdb, TamI
load TxtC_in_MpaD_frame_CA.pdb, TxtC
load RosC_in_MpaD_frame_CA.pdb, RosC
hide everything
show ribbon
color gray70, MpaD
color cyan, TamI
color salmon, TxtC
color green, RosC
bg_color white
orient
zoom all
set ray_opaque_background, off
