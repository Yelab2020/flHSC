### ### ### ###
### preparation
### ### ### ###
### import pipeline pkg
import matplotlib.pyplot as plt
import scanpy as sc
import numpy as np
import os
import bin2cell as b2c

### import system package
import argparse

os.environ['OMP_NUM_THREADS'] = '40'
os.environ['TF_NUM_INTRAOP_THREADS'] = '40'
os.environ['TF_NUM_INTEROP_THREADS'] = '40'

### get parameters
parser = argparse.ArgumentParser(description="Process some arguments.")
parser.add_argument("--key", type=str, help="Your sample name")
parser.add_argument("--path", type=str, help="Your space ranger output dir")
parser.add_argument("--outdir", type=str, help="Your output directory")
parser.add_argument("--source_image_path", type=str, help="Your visiumHD source image tif file")
parser.add_argument("--spaceranger_image_path", type=str, help="Your space ranger out image path")
parser.add_argument("--expand", type=str, help="If expand label")
args=parser.parse_args()
### test parameter
print(f"key={args.key}")
print(f"path={args.path}")
print(f"outdir={args.outdir}")
print(f"source_image_path={args.source_image_path}")
print(f"spaceranger_image_path={args.spaceranger_image_path}")
### define variables
key=args.key
path=args.path
outdir=args.outdir
source_image_path=args.source_image_path
spaceranger_image_path=args.spaceranger_image_path
expand=args.expand
print(f"key={key}")

### ### ### ###
### Running
### ### ### ###
### create output directory
os.makedirs(outdir, exist_ok=True)

### bin2cell step1: read visium
adata=b2c.read_visium(path,source_image_path = source_image_path,spaceranger_image_path = spaceranger_image_path)
adata.var_names_make_unique()
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.filter_cells(adata, min_counts=1)

### bin2cell step2: scale he
mpp = 0.3
image_path=outdir+"/"+key+"_he.tiff"
npz_path=outdir+"/"+key+"_he.npz"
b2c.scaled_he_image(adata, mpp=mpp, save_path=image_path)
b2c.destripe(adata)

### bin2cell step3: stardist using HE,thresh=0.1,llk used
b2c.stardist(image_path=image_path, 
             labels_npz_path=npz_path, 
             stardist_model="2D_versatile_he", 
             prob_thresh=0.1
            )

### bin2cell step4:load stardist res to obj
b2c.insert_labels(adata, 
                  labels_npz_path=npz_path, 
                  basis="spatial", 
                  spatial_key="spatial_cropped_150_buffer",
                  mpp=mpp, 
                  labels_key="labels_he"
                 )

### bin2cell step5:expand label
if expand=='TRUE':
    b2c.expand_labels(adata, 
                  labels_key='labels_he', 
                  expanded_labels_key="labels_he_expanded",
                  max_bin_distance=4
                 )

### bin2cell step pl:grid image, create image
image_path2=outdir+"/"+key+"_gex.tiff"
npz_path2=outdir+"/"+key+"_gex.npz"
b2c.grid_image(adata, "n_counts_adjusted", mpp=mpp, sigma=5, save_path=image_path2)

### bin2cell step6:segregation by secondary method
b2c.stardist(image_path=image_path2, 
             labels_npz_path=npz_path2, 
             stardist_model="2D_versatile_fluo", 
             prob_thresh=0.01, 
             nms_thresh=0.1
            )

### bin2cell step7:load res to obj
b2c.insert_labels(adata, 
                  labels_npz_path=npz_path2, 
                  basis="array", 
                  mpp=mpp, 
                  labels_key="labels_gex"
                 )

### bin2cell step8:merge he and gex res
if expand=='TRUE':
    b2c.salvage_secondary_labels(adata, 
                             primary_label="labels_he_expanded", 
                             secondary_label="labels_gex", 
                             labels_key="labels_joint"
                            )
else:
    b2c.salvage_secondary_labels(adata,
                             primary_label="labels_he",
                             secondary_label="labels_gex",
                             labels_key="labels_joint"
                            )
### bin2cell step9:bin2cell
cdata = b2c.bin_to_cell(adata, labels_key="labels_joint", spatial_keys=["spatial", "spatial_cropped_150_buffer"])

### stap10:save the results into a h5ad file
adata.obs.to_csv(outdir+'/'+key+'_b2c_obs.csv',index=True,sep=',')
cdata.write_h5ad(outdir+'/'+key+'_b2c.h5ad')
adata.write_h5ad(outdir+'/'+key+'_b2c_raw.h5ad')
