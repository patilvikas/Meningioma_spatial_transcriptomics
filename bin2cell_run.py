#in this version we only use the H&E-based IDs
#usage python bin2cell_run.py sampleID

##importing
import matplotlib.pyplot as plt
import scanpy as sc
import numpy as np
import json
import os
import sys
#from stardist.models import StarDist2D  # Add this import statement
import bin2cell as b2c
#from bin2cell import read_visium


#get sample 
sample = sys.argv[1]

#find the tiff filename
tif_file = [file for file in os.listdir('spatial') if file.endswith('.tif')]
tif_file = tif_file[0]

path = "binned_outputs/square_002um/"
#the image you used for --image of spaceranger, that's the one the spatial coordinates are based on

source_image_path = os.path.join('spatial/', tif_file)
spaceranger_image_path = "spatial"

json_file_path = 'binned_outputs/square_002um/spatial/scalefactors_json.json'
with open(json_file_path, 'r') as f:
        params = json.load(f)  # json.load() expects a file object, not a string
mpp = params['microns_per_pixel']

adata = b2c.read_visium(path, source_image_path = source_image_path)
adata.var_names_make_unique()
#adata

sc.pp.filter_genes(adata, min_cells=3)
sc.pp.filter_cells(adata, min_counts=1)

b2c.scaled_he_image(adata, mpp=mpp, save_path="stardist/he.tiff")
b2c.destripe(adata,adjust_counts=True)


#here is the main segmentation algorithm
b2c.stardist(image_path="stardist/he.tiff", 
             labels_npz_path="stardist/he.npz", 
             stardist_model="2D_versatile_he", 
             prob_thresh=0.01
            )

#add labels (nuclei)
b2c.insert_labels(adata, 
                  labels_npz_path="stardist/he.npz", 
                  basis="spatial", 
                  spatial_key="spatial_cropped_150_buffer",
                  mpp=mpp, 
                  labels_key="labels_he"
                 )


#here we expand nuclei to include cell data
b2c.expand_labels(adata, 
                  labels_key='labels_he', 
                  expanded_labels_key="labels_he_expanded"
                 )

#bdata = adata[mask]

#the labels obs are integers, 0 means unassigned

#run bin2cell and save object
cdata = b2c.bin_to_cell(adata, labels_key="labels_he_expanded", spatial_keys=["spatial", "spatial_cropped_150_buffer"])

cdata.write_h5ad('stardist/b2c.h5ad')

