
<!-- README.md is generated from README.Rmd. Please edit that file -->

# sptmtracks

<!-- badges: start -->

[![GitHub
issues](https://img.shields.io/github/issues/tjgu/sPTMTracks)](https://github.com/tjgu/sPTMTracks/issues)
[![GitHub
pulls](https://img.shields.io/github/issues-pr/tjgu/sPTMTracks)](https://github.com/tjgu/sPTMTracks/pulls)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![Bioc release
status](http://www.bioconductor.org/shields/build/release/bioc/sptmtracks.svg)](https://bioconductor.org/checkResults/release/bioc-LATEST/sptmtracks)
[![Bioc devel
status](http://www.bioconductor.org/shields/build/devel/bioc/sptmtracks.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/sptmtracks)
[![Bioc downloads
rank](https://bioconductor.org/shields/downloads/release/sptmtracks.svg)](http://bioconductor.org/packages/stats/bioc/sptmtracks/)
[![Bioc
support](https://bioconductor.org/shields/posts/sptmtracks.svg)](https://support.bioconductor.org/tag/sptmtracks)
[![Bioc
history](https://bioconductor.org/shields/years-in-bioc/sptmtracks.svg)](https://bioconductor.org/packages/release/bioc/html/sptmtracks.html#since)
[![Bioc last
commit](https://bioconductor.org/shields/lastcommit/devel/bioc/sptmtracks.svg)](http://bioconductor.org/checkResults/devel/bioc-LATEST/sptmtracks/)
[![Bioc
dependencies](https://bioconductor.org/shields/dependencies/release/sptmtracks.svg)](https://bioconductor.org/packages/release/bioc/html/sptmtracks.html#since)
<!-- badges: end -->

Understanding how post-translational modifications (PTMs), including
glycosylation, influence protein function and disease requires
integrating three complementary dimensions: which residues are modified,
how modification levels vary across patient samples, and where modified
residues occur within protein sequence and three-dimensional structure.
Existing PTM visualization tools are often limited to pre-annotated
sites or sequence-level displays and generally do not integrate
quantitative mass spectrometry (MS) data with structural context and
patient-level clinical variables. sPTMtracks is an Rshiny dashboard
which addresses this gap by providing an interface for interactive
visualization of site-specific PTMs that integrates quantitative MS
measurements with the linear protein sequence and AlphaFold-predicted
three-dimensional structure.

## Installation instructions

Get the latest stable `R` release from
[CRAN](http://cran.r-project.org/). Then install the development version
of `sptmtracks` from GitHub:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

BiocManager::install("tjgu/sPTMTracks")
```

Once the package is available from
[Bioconductor](http://bioconductor.org/), it can be installed with:

``` r
# BiocManager::install("sptmtracks")
```

## Quickstart

The following example demonstrates the basic workflow using the included
CPTAC example dataset.

``` r
library("sptmtracks")

# Load example data
data(cptac_example)

# Construct the sPTMtracksData object
obj <- sPTMtracksData(
    diffexp = cptac_example$diffexp,
    expression = cptac_example$expression,
    sample_metadata = cptac_example$sample_metadata,
    feature_metadata = cptac_example$feature_metadata
)

# Standardize the input data
obj <- standardizeData(obj)

# Explore available visualizations
availablePlots(obj)
#> # A tibble: 7 × 4
#>   plot             available missing_required missing_optional
#>   <chr>            <lgl>     <list>           <list>          
#> 1 gene_selector    TRUE      <chr [0]>        <chr [0]>       
#> 2 diffexp_controls TRUE      <chr [0]>        <chr [0]>       
#> 3 lollipop         TRUE      <chr [0]>        <chr [0]>       
#> 4 volcano          TRUE      <chr [0]>        <chr [0]>       
#> 5 alphafold        TRUE      <chr [0]>        <chr [0]>       
#> 6 functional       TRUE      <chr [0]>        <chr [0]>       
#> 7 heatmap          TRUE      <chr [0]>        <chr [0]>
```

To launch the Shiny application for this object:

``` r
app <- run_app(obj, dataset_name = "CPTAC PDAC example")
shiny::runApp(app)
```

The protein annotation and AlphaFold views retrieve data from UniProt
and AlphaFold, so they need an internet connection.

For a walkthrough of data construction, standardization, accessors, site
summaries and protein ID mapping, and for how to launch the Shiny
application, see the package vignette.

## Citation

To cite sPTMTracks, use:

``` r
# citation("sptmtracks")
```

The package also relies on numerous R and Bioconductor packages, whose
authors are acknowledged in the package vignette and associated
publications.

## Support and contributions

For bug reports, feature requests, or questions about the package,
please use the GitHub issue tracker.

For questions related to Bioconductor usage, you can also visit the
Bioconductor support site.

## Code of Conduct

Please note that the sPTMTracks project is released with a Contributor
Code of Conduct. By contributing to this project, you agree to abide by
its terms.
