# ---------- Insert one H into the relaxed reference ------
create_atoms 2 single __X__ __Y__ __Z__ units box

# Fixed shell already has type 3 in relaxed0_ref.data
group gpshell type 3
group gpfree subtract all gpshell
fix fixshell gpshell setforce 0.0 0.0 0.0
velocity gpshell set 0.0 0.0 0.0

reset_timestep 0
compute Eatom all pe/atom
compute Esum all reduce sum c_Eatom

thermo 100
thermo_style custom step temp c_Esum v_nH pxx pyy pzz lx ly lz
thermo_modify flush yes lost warn

run 0
minimize 0 1e-4 10000 10000

# Save the final relaxed H position (one H atom, type 2).
group gpH_final type 2
write_dump gpH_final custom relaxed0_H.dump id type xu yu zu

variable etot equal c_Esum
print "E_DIS_H $(v_etot)" file E.txt
