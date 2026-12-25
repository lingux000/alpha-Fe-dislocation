# ---------- Build one mixed dislocation with Atomsk -----
shell atomsk --create bcc ${a0} ${elem} &
  orient [${x1}_${x2}_${x3}] [${y1}_${y2}_${y3}] [${z1}_${z2}_${z3}] &
  -duplicate ${xcell} ${ycell} ${zcell} &
  -prop ${cijfile} &
  -disloc $(v_xdis) $(v_ydis) mixed Z Y $(v_bx) $(v_by) $(v_bz) &
  -wrap -ow model.lmp

read_data model.lmp add append
