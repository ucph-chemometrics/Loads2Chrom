# Loads2Chrom


Chemometric models (e.g. PARAFAC, PARAFAC2, MCR) can help to separate and purify overlapping peaks in GC-MS datasets into unique elution time and mass spectral profiles. However, software incompatibilities have prevented the modeled mass spectra from being easily compared to mass spectral databases. Recently, new software was developed to allow the identification of modeled peaks via the open-source chromatography and mass spectrometry software OpenChrom. 

On this page you can download software to convert model loadings of GC-MS peaks to *.mpl files, used by OpenChrom. In OpenChrom, the loadings can be converted to other formats or identified using NIST11 and NIST08.

To match modelled GC-MS peaks with spectra in NIST databases via OpenChrom, you will need:

- One or more models (e.g. PARAFAC, PARAFAC2, MCR) of GC-MS peaks

- OpenChrom the open source chromatography software. Get it here.

- Either loads2chrom.m (runs with a licenced version of MATLAB) or loads2chrom_XX.zip (runs with the free MATLAB Compiler Runtime). This converts the model loadings from matrix format to the mpl format.

- Access to a NIST mass spectral database

**Associated paper**
>
>Murphy, K. R.; Wenig, P.; Parcsi, G.; Skov, T.; Stuetz, R. M., Characterizing odorous emissions using new software for identifying peaks in chemometric models of gas chromatography–mass spectrometry datasets. *Chemometrics and Intelligent Laboratory Systems* 2012, *118*, 41-50. DOI: <https://doi.org/10.1016/j.chemolab.2012.07.006>
>
>Please cite our work if you use this tool.

## Instructions

See `Help for Loads2Chrom v1.0.pdf`for help as well as the ´readme.txt´ contained in each of the two folders containing Loads2Chrom. 