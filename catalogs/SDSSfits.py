from astropy.io import fits
import sys
import os
sys.path.insert(0, os.path.abspath(   os.path.dirname(__file__)) + '/..')
from coords.coords import SectorCoords
from .catalog import Catalog


class SDSSfits(Catalog):
    """SDSS DR16 quasar catalog (DR16Q_v4), split by SDSS/split_cameras.py.

    Every column in the file becomes an attribute with the same name, plus
    the pixel coordinates.  Columns in band_columns hold one value for each
    SDSS band, and are split up as, e.g., PSFMAG_u ... PSFMAG_z.
    """

    bands = 'ugriz'
    band_columns = ['PSFFLUX', 'PSFFLUX_IVAR', 'PSFMAG', 'PSFMAGERR',
                    'EXTINCTION']
    pixel_keys = ['camcol','camrow','ccd','ccdcol','ccdrow']

    def __init__(self, ifile, ignore_image_buffer=False):
        with fits.open(ifile) as f:
            data = f[1].data

            fstem = os.path.basename(ifile)
            sector = 's' + str(int(fstem.split('_')[2][1:])) #str and int to strip leading zeros
            cam = int(fstem.split('_')[3][-6]) - 1

            i_band = self.bands.index('i')
            out = self.get_pix(sector, cam, data['RA'], data['DEC'],
                               data['PSFMAG'][:,i_band],
                               ignore_image_buffer=ignore_image_buffer)
            idx = out[8]
            data = data[idx]

        keys, arrays = self.split_columns(data)
        self.keys = keys + self.pixel_keys
        super(SDSSfits,self).__init__(self.keys, arrays + list(out[0:5]))

        self.ra = self.RA
        self.dec = self.DEC
        #all catalogs must have obj_name attribute
        self.obj_name = self.SDSS_NAME

    @classmethod
    def split_columns(cls, data):
        keys, arrays = [], []
        for name in data.names:
            if name in cls.band_columns:
                for ii,band in enumerate(cls.bands):
                    keys.append(name + '_' + band)
                    arrays.append(data[name][:,ii])
            else:
                keys.append(name)
                arrays.append(data[name])
        return keys, arrays
