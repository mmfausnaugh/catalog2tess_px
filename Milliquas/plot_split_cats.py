import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
import glob

F = plt.figure()
ax1 = F.add_subplot(111,projection='mollweide')
colors = ['brown','yellow','k','b','c','m','r','orange','purple','pink','g','xkcd:light purple','xkcd:forest green']
for ii in range(13):
    flist = glob.glob('s{:02d}/*'.format(ii+1))
    for f in flist:
        ra,dec = np.genfromtxt(f,unpack=1,usecols=(1,2),delimiter=',')
        print(f,'min:',ra.min(),dec.min(),'max:',ra.max(),dec.max())

        ax1.scatter(ra*np.pi/180 - np.pi, dec*np.pi/180,color=colors[ii])

plt.show()
