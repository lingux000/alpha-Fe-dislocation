atomsk建模时需要指定cut plane
screw dislocation没有固定的slip plane，但建模时仍要指定cut plane参数。
不同cut plane会导致screw dislocation的初始结构略有不同，core energy略有差异，猜测应该是优化到了local minima，退火后应该能消除这一差异。
100 screw的line energy大于100 edge，应该是来源于Fe的elastic anisotropy，100方向的Young's Modulus仅为139.2 GPa，而100晶带的shear modulus却高达116.1 GPa。如果按v=E/2G-1算的话，泊松比v=-0.4，导致该方向的screw dislocation能量反而高于edge