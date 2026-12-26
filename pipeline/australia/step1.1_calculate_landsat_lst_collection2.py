#!/usr/bin/env python3
"""
Script: step1.1_calculate_landsat_lst_collection2.py
Objective: Calculate Landsat 8 and 9 land surface temperature (LST) with a split-window algorithm from Landsat Collection 2 Level-1 scenes.
Author: Yi Yu (with assistance from Claude)
Created: Unknown
Last updated: 2024-07-30
Inputs: Landsat Collection 2 Level-1 scenes as tar archives; study_sites.csv with the Landsat path and row of every tile.
Outputs: <store>/0_landsat_lst/<path_row>/<scene>_LST.TIF, in kelvin on the grid of the scene.
Usage: python pipeline/australia/step1.1_calculate_landsat_lst_collection2.py <site number 0-11>
Dependencies: pandas, rasterio, pylandtemp

Reference only: the paths below point to the internal storage where this step was run, so the
script does not run elsewhere as written.
"""

import os
import re
import sys
import tarfile

import pandas as pd
import rasterio
from pylandtemp import split_window

# The site table gives the Landsat path and row of each tile; the argument selects one site.
namelist = pd.read_csv('/g/data/os22/users/yu/agri_drought/0_code/0_study_sites.csv')
sitenum = int(sys.argv[1])

for tile_number in namelist['landsat_tile(s)'][sitenum:(sitenum+1)]:

    lsat_path = '/g/data/da82/AODH/USGS/L1/Landsat/C2/%s/' % tile_number
    extr_path = '/g/data/os22/users/yu/agri_drought/0_landsat_lst/'

    print(lsat_path)

    if not os.path.exists('%s/%s' % (extr_path, tile_number)):
        os.mkdir('%s/%s' % (extr_path, tile_number))

    # Each scene has its own folder with one tar archive. LC8 and LC9 are Landsat 8 and Landsat 9.
    fname = [f for f in os.listdir(lsat_path) if re.match('LC8', f) or re.match('LC9', f)]

    for t in range(0, len(fname)):
        print(fname[t])
        for tt in os.listdir('%s%s/' % (lsat_path, fname[t])):
            if tt.endswith('.tar'):
                tar_name = '%s%s/%s' % (lsat_path, fname[t], tt)
                tar = tarfile.open(tar_name, "r:")
                sub_names = tar.getnames()
                # The method needs the red (B4), near-infrared (B5) and two thermal bands (B10, B11).
                for i in sub_names:
                    if i.endswith('B4.TIF'):
                        tar.extract(i, path=extr_path)
                        redband = i
                    elif i.endswith('B5.TIF'):
                        tar.extract(i, path=extr_path)
                        nirband = i
                    elif i.endswith('B10.TIF'):
                        tar.extract(i, path=extr_path)
                        tempband10 = i
                    elif i.endswith('B11.TIF'):
                        tar.extract(i, path=extr_path)
                        tempband11 = i
                tar.close()

                # The digital numbers are read as floating-point values for the algorithm.
                with rasterio.open(extr_path+redband) as src:
                    redImage = src.read(1).astype('f4')

                with rasterio.open(extr_path+nirband) as src:
                    nirImage = src.read(1).astype('f4')

                with rasterio.open(extr_path+tempband10) as src:
                    tempImage10 = src.read(1).astype('f4')

                with rasterio.open(extr_path+tempband11) as src:
                    tempImage11 = src.read(1).astype('f4')

                # Split-window LST of Jimenez-Munoz et al. with the NDVI-based emissivity of Avdan and
                # Jovanovska.
                print('starting calculate lst')

                lst_image_split_window = split_window(
                    tempImage10,
                    tempImage11,
                    redImage,
                    nirImage,
                    lst_method = 'jiminez-munoz',
                    emissivity_method = 'avdan',
                    unit='kelvin'
                )

                # Write the LST on the grid of the scene and delete the extracted bands.
                with rasterio.open('%s/%s/%s' % (extr_path, tile_number, redband.replace('B4','LST')),'w',driver = 'GTiff',
                        height = lst_image_split_window.shape[0],
                        width = lst_image_split_window.shape[1],
                        count = 1,
                        crs = src.crs,
                        transform = src.transform,
                        dtype = lst_image_split_window.dtype
                ) as dst:
                    dst.write(lst_image_split_window, 1)

                os.remove(extr_path+redband)
                os.remove(extr_path+nirband)
                os.remove(extr_path+tempband10)
                os.remove(extr_path+tempband11)
