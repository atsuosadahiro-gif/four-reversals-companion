import matplotlib.pyplot as plt,csv
from matplotlib.ticker import FormatStrFormatter
plt.rcParams.update({'pdf.fonttype':42,'font.size':10})
r=list(csv.DictReader(open('bounds.csv')))[8:19]
x=[int(a['h']) for a in r]
g,l=[[int(a[k+'_lo_E16'])/1e16 for a in r] for k in ('G','L')]
fig,ax=plt.subplots(figsize=(7,2.65))
ax.plot(x,l,'--s',color='#a04d17',lw=1.5,ms=4,markerfacecolor='white',label='Maximum gross gain  L')
ax.plot(x,g,'o-',color='#104b70',lw=1.8,ms=4,label='Purchase threshold  G')
ax.axhline(.46,color='#333333',lw=1,ls=':')
ax.text(18.7,.457,'Price  0.46',ha='right',va='top',fontsize=9)
ax.set(xticks=x,yticks=[.43,.45,.47,.49],xlabel='Number of pairs',ylabel='Gain or price',ylim=(.425,.498))
ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
ax.spines[['top','right']].set_visible(False)
ax.legend(loc='lower right',frameon=False,fontsize=9)
fig.tight_layout(pad=.3);fig.savefig('thresholds.pdf')
