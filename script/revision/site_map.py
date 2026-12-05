import geopandas as g, warnings, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, numpy as np
warnings.simplefilter('ignore'); w=g.read_file(g.datasets.get_path('naturalearth_lowres'))
S=[("CA-Oas",53.629,-106.198,530,0.3),("DK-Sor",55.486,11.645,55,9.0),("FR-Fon",48.476,2.780,103,11.4),("IT-Col",41.849,13.588,1560,6.3),("JP-Api",40.001,140.937,831,6.1),("JP-Spp",42.987,141.385,173,6.2),("JP-Tak",36.146,137.423,1420,6.7),("US-Bar",44.065,-71.288,272,6.2),("US-Ha1",42.538,-72.172,340,6.6),("US-MMS",39.323,-86.413,275,10.9),("US-Moz",38.744,-92.200,219,12.1),("US-Pfa",45.946,-90.272,470,4.3),("US-UMB",45.560,-84.714,234,5.8),("US-UMd",45.563,-84.698,239,5.8),("US-WCr",45.806,-90.080,520,4.0)]
P=[("North America",(-112,-64,33,58)),("Europe",(-6,22,38,59)),("Japan",(128,147,31,46))]
wr=[(b[1]-b[0])*np.cos(np.radians((b[2]+b[3])/2)) for _,b in P]
fig,ax=plt.subplots(1,3,figsize=(11,4.2),gridspec_kw={'width_ratios':wr,'wspace':.06}); cm=plt.cm.viridis; tmin,tmax=0,12.5
off={"US-UMd":(6,-9),"US-UMB":(6,5),"US-Pfa":(-6,7),"US-WCr":(-8,-11),"US-Ha1":(6,-9),"US-Bar":(6,5),"JP-Spp":(7,3),"JP-Api":(7,-3),"JP-Tak":(-10,-12),"US-Moz":(-7,6)}
for a,(name,b) in zip(ax,P):
    w.plot(ax=a,color='#eef0ee',edgecolor='#9aa39c',linewidth=.5); a.set_xlim(b[0],b[1]); a.set_ylim(b[2],b[3]); a.set_aspect(1/np.cos(np.radians((b[2]+b[3])/2)))
    a.set_facecolor('#f9fbfd'); a.set_title(name,fontsize=10,loc='left'); a.tick_params(labelsize=7,length=2); a.grid(color='#d5dbe0',linewidth=.4)
    for s,la,lo,el,t in S:
        if b[0]<lo<b[1] and b[2]<la<b[3]:
            sc=a.scatter(lo,la,s=25+el/7,c=[t],cmap=cm,vmin=tmin,vmax=tmax,edgecolor='black',linewidth=.6,zorder=3)
            dx,dy=off.get(s,(7,4)); a.annotate(s,(lo,la),xytext=(dx,dy),textcoords='offset points',fontsize=7.5,ha='left' if dx>0 else 'right',zorder=4)
ax[0].set_ylabel('Latitude (°N)',fontsize=8); ax[1].set_xlabel('Longitude (°E)',fontsize=8)
cb=fig.colorbar(sc,ax=ax,orientation='horizontal',fraction=.05,pad=.13,aspect=45); cb.set_label('Mean annual temperature (°C)',fontsize=8); cb.ax.tick_params(labelsize=7)
for el in (100,500,1500): ax[2].scatter([],[],s=25+el/7,c='white',edgecolor='black',linewidth=.6,label=f'{el} m')
ax[2].legend(title='Elevation',fontsize=7,title_fontsize=7.5,loc="upper left",frameon=True,labelspacing=1.0,borderpad=.8)
fig.savefig('Figure_S1_site_map.png',dpi=300,bbox_inches='tight'); fig.savefig('prev.png',dpi=70,bbox_inches='tight')
