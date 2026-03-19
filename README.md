# DipCover

## This repository
This is the repository for DipCover, a tool to detect RNA modifications in Illumina-based sequencing methods such as RiboMeth-seq [1]

It contains the DipCover code, as well as the code used to generate the figures for the publication (under review)

The DipCover functions are found in ./dipcover_functions.R and can be loaded with source("./dipcover_functions.R"). A Bioconductor package will be created in the future.

The code to recreate paper results is found in ./dipcover_paper.R and outputs to ./results_paper

The preprocessing pipeline scripts are in ./pipeline, and the outputs necessary to recreate the results are in ./pipeline_out

DipCover is benchmarked against prior methods. The code for prior methods was obtained from https://github.com/FlorianPichot/RiboMethSeqPipeline and edited. The edited version is Pichot_Standard_RiboMethSeq_script_5prime3prime_Score2.R and outputs to ./results_pichot_w2 or ./results_pichot_w6 depending on the size of the moving window (2 or 6)

## Reproducibility
The results included in the paper can be recreated by running ./dipcover_paper.R

It is not necessary to re-run the pipeline as all files required by ./dipcover_paper.R are alreeady included in ./pipeline_out

It may be necessary to install missing libraries and edit the working directory.

## Documentation
More detailed documentation will be included in the future. The quick start guide is found below.

Inputs: DipCover requires input files with tab-separated columns for sequence, position and coverge
```
  5S	1	3692
  5S	2	3954
  5S	3	4403
  ...
  28S	5068	11338
  28S	5069	10314
  28S	5070	438
```

These files can be read into R with the function rms_load_coverage, which returns a list containing the whole dataset
```
rms_load_coverage(cov_path, fasta_path, pattern=(.*), trancript_subset=c("18S", "28S", "5.8S"))

  cov_path:           path to folder containing coverage files
  fasta_path:         path to reference fasta
  pattern:            (optional) coverage file pattern, including a capture group for the intended sample name. (.*) by default, which uses all files in cov_path
  trancript_subset:   (optional) character vector with subset of trancripts to analyze
```

The entire DipCover pipeline for detection and quantification of RNA modifications can be ran with the function dip_cover
```
dip_cover = function(dataset, scaleC=10, baseline_window=9, 
                     baseline_degree=1, baseline_kernel="tria",
                     psi_odds=0.09644195, cdf_psi=NULL, 
                     f=0.33, alpha=0.05,
                     quant_window=3, quant_degree=1, quant_kernel="tria")

  dataset:            dataset list as returned by rms_load_coverage
  scaleC:             (optional) scale factor applied prior to log transformation
  baseline_window:    (optional) size of the window used to estimate baseline coverage for detection of modified sites
  baseline_degree:    (optional) degree of the local polynomial used to estimate baseline coverage for detection of modified sites
  baseline_kernel:    (optional) weight kernel used to estimate baseline coverage for detection of modified sites
  psi_odds:           (optional) prior odds of pseudouridylation
  cdf_psi:            (optional) zscore cumulative density function for pseudouridine sites. psi correction is not applied if NULL
  f:                  (optional) minimum fraction of samples with p < alpha required to call a site as modified
  alpha:              (optional) alpha level required to call a site as modified
  quant_window:       (optional) size of the window used to estimate baseline coverage for quantification of modified sites
  quant_degree:       (optional) degree of the local polynomial used to estimate baseline coverage for quantification of modified sites
  quant_kernel:       (optional) weight kernel used to estimate baseline coverage for quantification of modified sites
```

## References
[1] Marchand, V., Blanloeil-Oillo, F., Helm, M. & Motorin, Y. Illumina-based RiboMethSeq approach for mapping of 2′-O-Me residues in RNA. Nucleic Acids Res 44, e135 (2016). <br>