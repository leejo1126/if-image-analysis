import numpy as np
import time, os, sys, glob
from urllib.parse import urlparse
import matplotlib.pyplot as plt
import matplotlib as mpl
from cellpose import utils, io
from skimage.measure import label as skiLabel
from tifffile import TiffFile
import math, cv2, skimage, scipy, scipy.ndimage
#import cv2
import tifffile as tifff
from skimage.measure import regionprops
from scipy.spatial.distance import cdist
from collections import defaultdict

myModel = "cyto3"
zdim = 0 ## 0 for zyx, 2 for xyz 

saveRaw=1
diam_um = 15 #Expected cell diameter in microns
blurfactor=1 #Put to 0 if you fo not want to blur image befre segmentation, blurring is sometinme beneficial

pixelSize=0.108
Spacing=0.14
## this will list your files -- check whether this is correct and change your variables if not


from cellpose import models, io

from skimage import measure as skiMeasure



# DEFINE CELLPOSE MODEL
# model_type='cyto' or model_type='nuclei'
model = models.CellposeModel(gpu=True,
                               pretrained_model=myModel)

chan = [0,0]
dapi=0
# with TiffFile(filename) as tif:
#     metadata = tif.imagej_metadata



cutoff=11


anisotropy=math.ceil(abs(Spacing/(diam_um/30)))

#filename = "D:\C3_MAX\MAX_sample_0_C3.tif"
#outname = "D:\C3_MAX\MAX_sample_0_C3_kln"
folder = r"D:\\2025-07-26_20kb_cas9_test\\"
outfolder = r"D:\\2025-07-26_20kb_cas9_test\\masks\\"

# This will create the output folder if it doesn't exist.
os.makedirs(outfolder, exist_ok=True)

files = os.listdir(folder)

for file in files:
    if file.endswith('C3_MAX.tif'):
        # --- Construct full input and output paths ---
        input_filepath = os.path.join(folder, file)
        
        # Create a base name for all output files and join it with the output folder
        base_name = file.rsplit('.', 1)[0]
        output_prefix = os.path.join(outfolder, f"{base_name}_cellpose")

        print(f"Processing: {input_filepath}")
        print(f"Saving results to: {output_prefix}_*.tif/npz/npy")

        # Use the full path to read the image
        img = io.imread(input_filepath)

        pxScale = pixelSize * 30 / diam_um
        print('original size:')
        print(img.shape)

        img_scaled = np.zeros((img.shape[0], round(img.shape[1] * pxScale), round(img.shape[2] * pxScale)))
        img_blur = np.zeros((img_scaled.shape))
        print('rescaled size:')
        print(img_scaled.shape)

        print('anisotropy:')
        print(anisotropy)

        print('Min Intensity Value (1%)')
        print(np.quantile(img[img > 0], 0.01))

        img[img == 0] = np.quantile(img[img > 0], 0.01)

        for i in range(img.shape[0]):
            img_scaled[i, :, :] = scipy.ndimage.zoom(img[i, :, :], pxScale, order=3)
            img_blur[i, :, :] = scipy.ndimage.gaussian_filter(img_scaled[i, :, :], blurfactor)

        print('preprocessing done')

        # %% [markdown]
        # initializing, then running the cellpose, running each movie takes ~6 mins
        # %%
        masks_scaled_blur = np.zeros((img_scaled.shape))
        for i in range(img_blur.shape[0]):
            masks_frame, flows_blur, styles_blur = model.eval(img_blur[i, :, :], diameter=30,
                                                                    flow_threshold=0.4, cellprob_threshold=0.0,
                                                                    batch_size=8, )
            masks_scaled_blur[i, :, :] = masks_frame
            if i%20 == 0:
                print('processing frame: ', i)

        # %% [markdown]
        # Now rescale and save masks
        # %%
        masks = np.zeros(img.shape, dtype=masks_scaled_blur.dtype)
        for i in range(img.shape[0]):
            masks[i, :, :] = scipy.ndimage.zoom(masks_scaled_blur[i, :, :], (
            img.shape[1] / masks_scaled_blur.shape[1], img.shape[2] / masks_scaled_blur.shape[2]), order=0)

        if saveRaw == 1:
            # Use the output_prefix to save in the correct folder
            np.savez(output_prefix + "_segm_raw.npz", masks)

        # %% [markdown]
        # these are regionprops, which isn't needed for now?
        # %%
        masks_int = masks.astype('uint16')

        # %% [markdown]
        # Doing type change to not get skiMeasure upset
        # %%
        masks_regionprops = skiMeasure.regionprops_table(masks_int, properties=('area', 'label', 'centroid', 'bbox'))

        # %%
        # --- Save all final results to the outfolder ---
        tifff.imwrite(output_prefix + "_cp_masks.tif",
                                     np.uint16(masks_int[:, np.newaxis, :, :]),
                                     imagej=True,
                                     resolution=(1 / pixelSize, 1 / pixelSize))

        np.savez(output_prefix + "_segm.npz", masks_int)
        np.save(output_prefix + "_regionProps.npy", masks_regionprops)
        
        print('finished with ' + file)
