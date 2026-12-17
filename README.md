# Human Dream Decoding

![sleep.jpg](sleep.jpg)

This work has been published in *Science*,

Horikawa, T., Tamaki, M., Miyawaki, Y., & Kamitani, Y. (2013) "Neural decoding of visual imagery during sleep" Science 340, 639-642. <http://science.sciencemag.org/content/340/6132/639.long>

## Usage

### Download fMRI data

BrainLiner, which originally hosted the data for this repository, has been shut down.

To reproduce the decoding analyses, you need the preprocessed data for all three subjects in the `data/preproc/` directory. The same dataset as the one on BrainLiner will be released on figshare. It is now in preparation, and the link will be added here once it is available.

Separately, preprocessed fMRI data for two subjects, released for [Horikawa & Kamitani (2017)](https://doi.org/10.3389/fncom.2017.00004), are available at [figshare](https://doi.org/10.6084/m9.figshare.30284458).
Note that the scripts in this repository cannot be run on these files as they are, because the file names and data format are different.

For inquiries about the data, please contact <kamitanilab@gmail.com>.

### fMRI data preprocessing

This step is not necessary if you use the preprocessed data. The preprocessed data were created from the raw fMRI data with `code/convertRawDatatoPreprocessedData.m`. The raw fMRI data are not currently available for download.

### Perform stimulus-to-dream decoding analysis

To perform decoding analyses, change directory to `code/` and type the following in the MATLAB terminal:

``` matlab
>> Perception2SleepDecoding_BATCH
```

This script performs the pair-wise decoding for all categories for all the subjects, and produces histograms of decoding accuracy for all the pairs (cf. Figure 3B in the original paper).

## Copyright and License

Copyright (c) 2015 ATR Department of Neuroinformatics

The data provided here is released under the Open Data Commons Attribution License, ODC BY (<http://opendatacommons.org/licenses/by/>).

The scripts provided here are released under the MIT license (<http://opensource.org/licenses/mit-license.php>).

Contact: <kamitanilab@gmail.com>
