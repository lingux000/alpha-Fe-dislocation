# ---------- Per-angle geometry variables ----------------
variable a0 equal 2.8553
variable elem string 'Fe'

# New axes (generator supplies the reduced integer directions)
variable x1 equal __X1__
variable x2 equal __X2__
variable x3 equal __X3__
variable y1 equal __Y1__
variable y2 equal __Y2__
variable y3 equal __Y3__
variable z1 equal __Z1__
variable z2 equal __Z2__
variable z3 equal __Z3__

variable cijfile string '__CIJ__'

# BCC shortest period: all three components odd -> half period
variable oddx equal "(abs(v_x1)%2==1)&&(abs(v_x2)%2==1)&&(abs(v_x3)%2==1)"
variable oddy equal "(abs(v_y1)%2==1)&&(abs(v_y2)%2==1)&&(abs(v_y3)%2==1)"
variable oddz equal "(abs(v_z1)%2==1)&&(abs(v_z2)%2==1)&&(abs(v_z3)%2==1)"

variable px equal "v_a0*sqrt(v_x1^2+v_x2^2+v_x3^2)/(1+v_oddx)"
variable py equal "v_a0*sqrt(v_y1^2+v_y2^2+v_y3^2)/(1+v_oddy)"
variable pz equal "v_a0*sqrt(v_z1^2+v_z2^2+v_z3^2)/(1+v_oddz)"

variable Lxy equal 140.0
variable Lz  equal 20.0

variable xcell equal "ceil(v_Lxy/v_px)"
variable ycell equal "ceil(v_Lxy/v_py)"
variable zcell equal "round(v_Lz/v_pz)"

variable xbox equal $(v_px*v_xcell)
variable ybox equal $(v_py*v_ycell)
variable zbox equal $(v_pz*v_zcell)

# Dislocation core position, small shift to avoid an atomic column
variable xdis equal $(v_xbox/2-v_px*0.005)
variable ydis equal $(v_ybox/2-v_py*0.005)

# b = a0/2[111] projected onto the new x/y/z axes
variable bx equal "(v_a0/2)*(v_x1+v_x2+v_x3)/sqrt(v_x1^2+v_x2^2+v_x3^2)"
variable by equal "(v_a0/2)*(v_y1+v_y2+v_y3)/sqrt(v_y1^2+v_y2^2+v_y3^2)"
variable bz equal "(v_a0/2)*(v_z1+v_z2+v_z3)/sqrt(v_z1^2+v_z2^2+v_z3^2)"
