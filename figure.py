"""Draw the proven parameter regions, with normalized units."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
ink='#17324B'
green='#137765'
light='#C6E8E0'
rust='#AE4823'
fig=plt.figure(figsize=(10.8,5.7),facecolor='white')
fig.text(.082,.9,'Where does the disk gain more capacitance?',fontsize=20,weight='bold',color=ink)
fig.text(.082,.834,'Convex plates of perimeter 2π in a uniform medium on both sides',fontsize=12,color=ink)
a=fig.add_axes([.1,.18,.835,.575])
a.set_xlim(0,np.pi)
a.set_ylim(.001,1000)
a.set_yscale('log')
a.set_facecolor(light)
A=np.linspace(1/3,np.pi-.00001,1600)
weak=(np.pi-A)/24
strong=6/(np.pi-A)
a.fill_between(A,weak,strong,color='#FFF0E2')
a.axvspan(0,1/3,color='#8FCFC0')
a.axvline(1/3,color=green,lw=1.2)
a.plot(A,weak,color=green,lw=2)
a.plot(A,strong,color=green,lw=2)
a.text(.165,.65,'All screening strengths',color=ink,fontsize=10,rotation=90,ha='center',va='center',weight='bold')
a.text(.50,92,'Derivative gap positive',color=green,fontsize=12,weight='bold')
a.text(.50,.0038,'Derivative gap positive',color=green,fontsize=12,weight='bold')
a.text(1.65,.47,'Sign still open',color=rust,weight='bold',fontsize=13,ha='center',va='center')
a.text(1.86,22,r'$\kappa \geq 6/(\pi-A)$',color=ink,fontsize=12)
a.text(1.86,.007,r'$\kappa \leq (\pi-A)/24$',color=ink,fontsize=12)
a.set_yticks([.001,.01,.1,1,10,100,1000],['0.001','0.01','0.1','1','10','100','1000'])
a.set_xticks([0,1/3,1,1.5,2,2.5,np.pi],['0','1/3','1','1.5','2','2.5','π'])
a.set_xlabel('Plate area A',color=ink,fontsize=11)
a.set_ylabel('Inverse screening length κ',color=ink,fontsize=11)
a.yaxis.set_minor_locator(FixedLocator([]))
a.tick_params(colors=ink,length=3)
for edge in a.spines.values():
    edge.set_visible(False)
fig.text(.1,.034,'The disk itself has zero gap. The shaded bounds are sufficient conditions and need not be sharp.',color=ink,fontsize=10)
fig.savefig('regions.png',dpi=180)
