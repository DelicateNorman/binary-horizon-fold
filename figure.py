import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from shoot import solve
from math import sqrt
ink,green,orange,blue="#16304A","#00685E","#A84916","#3D689B"
fig=plt.figure(figsize=(9.4,3.42),facecolor="#F3F7F8")
fig.text(.047,.895,"Where the two branches meet",size=15,color=ink,weight='bold')
fig.text(.047,.81,"Height measures log separation after subtracting its leading term. Both axes use units of q√L.",size=10,color=ink)
ax=fig.add_axes([.091,.205,.605,.526],facecolor="none")
Z=np.linspace(.34,1.62,401)
ax.plot(Z,-Z-1/(2*Z),color=ink,lw=2.1,label="Limiting curve")
ax.scatter([1/sqrt(2)],[-sqrt(2)],s=48,color=ink,zorder=5)
ax.axvline(1/sqrt(2),ls=":",lw=1,color=ink)
for L,c,mark in [(512,green,"o"),(64,blue,"s"),(16,orange,"^")]:
    X=np.r_[np.linspace(.355,.65,5),1/sqrt(2),np.linspace(.79,1.59,8)]
    Y=[solve(L,x)[0] for x in X]
    ax.plot(X,Y,color=c,lw=1.,marker=mark,ms=4.,label=f"L = {L}")
ax.set_xlim(.335,1.63); ax.set_ylim(-3.02,-1.28)
ax.spines[:].set_visible(False);ax.tick_params(colors=ink,length=0,labelsize=9)
ax.grid(axis="y",color="#CCD7DE",linewidth=.7);ax.set_axisbelow(True)
ax.set_xlabel("Polar clearance  x",size=10,color=ink)
ax.set_ylabel("Height  y",size=10,color=ink)
ax.legend(loc="upper left",bbox_to_anchor=(1.015,1.07),frameon=False,labelcolor=ink,fontsize=10)
fig.text(.72,.23,"Peak in the limit",size=10,color=green,weight="bold")
fig.text(.72,.13,r"$x=1/\sqrt{2},\quad y=-\sqrt{2}$",size=12,color=ink)
fig.savefig("fold.png",dpi=210)
