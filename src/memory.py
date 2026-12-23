import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,3,figsize=(10,2.45),layout='constrained',sharey=True)
for i,(ax,lo,hi,lab) in enumerate(zip(axs,[-.8,0,.3],[.8,.8,.8],[r'$\log_2 n$',r'$\frac{1}{2}\log_2 n$','0 bits'])):
 ax.set(xlim=(0,1),ylim=(-1,1),xticks=[],xlabel='Population p',title=['A   Crossing','B   Touching','C   Separated'][i])
 ax.add_patch(Rectangle((.06,lo),.88,hi-lo,fc='#ebf0f4',ec='#526b7a'))
 if i<2:
  ax.add_patch(Rectangle((.06,lo),.88,.12-lo,fc='#68baa8',ec='none'))
 ax.axhline(0,color='#17496c',ls='--',lw=1.2)
 ax.text(.5,-.44,lab,ha='center',va='center',fontsize=12,color='#092f48')
 ax.set_yticks([-.8,0,.8],['Below','0','Above'])
axs[0].set_ylabel('Entropy excess Δ')
fig.savefig('memory.pdf')
