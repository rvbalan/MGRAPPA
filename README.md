# MGRAPPA
Code and Other docs related to the MGRAPPA algorithm: Motion Corrected GRAPPA for MRI

Create folder 'results'
Run in Matlab:
MRI_grappa_motion_correction_MGRAPPA_PAPER.m

The code requires 'ChannelImage_sos.mat' for channel information; and 'sub-02_ses-01_T1w.nii' as raw data.
'sub-02_ses-01_T1w.nii' can be downloaded from: https://s3.amazonaws.com/openneuro.org/ds007561/sub-02/ses-01/anat/sub-02_ses-01_T1w.nii.gz?versionId=4GXYyE8uzbnztFEFaJG1xOd7U4pX4gX4

Program processes 71 slices and generates a total of 587 files: 13 .csv, 2.mat, and 472 .jpg.
Some files (142) are created in the local folder; rest (445) are saved in 'results' folder.
