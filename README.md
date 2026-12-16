
<!-- README.md is generated from README.Rmd. Please edit that file -->

**BioExtremeEvent**

<img src="https://raw.githubusercontent.com/VicoDelannoy/BioExtremeEvent/blob/main/BioExtremeEvent.png"
     align="right"
     width="120"
     alt="BioExtremeEvent">

<!-- badges: start -->

[![Website](https://github.com/VicoDelannoy/BioExtremeEvent/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/VicoDelannoy/BioExtremeEvent/actions/workflows/pkgdown.yaml)
[![R CMD
Check](https://github.com/VicoDelannoy/BioExtremeEvent/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/VicoDelannoy/BioExtremeEvent/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

<p align="left">

• <a href="#overview">Overview</a><br> •
<a href="#features">Features</a><br> •
<a href="#installation">Installation</a><br> •
<a href="#get-started">Get started</a><br> •
<a href="#long-form-documentations">Long-form documentations</a><br> •
<a href="#citation">Citation</a><br> •
<a href="#contributing">Contributing</a><br> •
<a href="#acknowledgments">Acknowledgments</a><br> •
<a href="#references">References</a>

</p>

## Overview

The R package `BioExtremeEvent` identifies and characterises an extreme
event in\
time and space for a given GPS point (e.g. a sampling site) or for every
pixel in a given area.

## Installation

You can install the development version from
[GitHub](https://github.com/VicoDelannoy/BioExtremeEvent) with:

``` r
## Install < remotes > package (if not already installed) ----
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

## Install < BioExtremeEvent > from GitHub ----
remotes::install_github("VicoDelannoy/BioExtremeEvent")
```

Then you can attach the package `BioExtremeEvent`:

``` r
library("BioExtremeEvent")
```

## Get started

For an overview of the main features of `BioExtremeEvent`, please read
the [Get
started](https://VicoMarbec.github.io/BioExtremeEvent/articles/BioExtremeEvent.html)
vignette.

## Long-form documentations

`BioExtremeEvent` provides 11 vignettes to learn more about the package:

- the [Get
  started](https://VicoMarbec.github.io/BioExtremeEvent/articles/BioExtremeEvent.html)
  vignette describes the core features of the package

- 0.1 [Download data from Copernicus Marine
  Services](https://vicodelannoy.github.io/BioExtremeEvent/articles/a_load_corpernicus.html).

- 0.2 [Convert temperature data to
  celsius](https://vicodelannoy.github.io/BioExtremeEvent/articles/b_convert_celsius.html).

- 1.  [Compute a
      baseline](https://vicodelannoy.github.io/BioExtremeEvent/articles/c_calc_baseline.html).

- 2.  [Identify extreme VALUE in the time
      serie](https://vicodelannoy.github.io/BioExtremeEvent/articles/d_id_extreme_day.html).

- 3.  [Identify extreme EVENT in the time
      serie](https://vicodelannoy.github.io/BioExtremeEvent/articles/e_id_extreme_event.html).

- 3.  bis [Check how an extreme event definition impacts the number of
      day of extreme event
      detected.](https://vicodelannoy.github.io/BioExtremeEvent/articles/f_calc_corrections.html).

- 4.  [Decribe extreme events through
      time](https://vicodelannoy.github.io/BioExtremeEvent/articles/g_calc_metrics_point.html).

- 5.  [Decribe the spatial features of exterme
      events](https://vicodelannoy.github.io/BioExtremeEvent/articles/h_calc_metrics_morpho.html).

- 6.  [Decribe how to escape from extreme
      events](https://vicodelannoy.github.io/BioExtremeEvent/articles/j_calc_metrics_escape.html).

- 7.  [Merge different output in one
      dataset](https://vicodelannoy.github.io/BioExtremeEvent/articles/k_data_merge.html).

## Citation

Please cite `BioExtremeEvent` as:

> Delannoy Victoria, Cabrol Nicolas, Casajus Nicolas, Fièvre Céleste,
> Loiseau Nicolas & Villéger Sébastien, (2026) BioExtremeEvent: An R
> package to **characterise extreme event**. R package version 1.0.0
> <https://github.com/VicoMarbec/BioExtremeEvent/>

## Contributing

All types of contributions are encouraged and valued. For more
information, check out our [Contributor
Guidelines](https://github.com/VicoMarbec/BioExtremeEvent/blob/main/CONTRIBUTING.md).

Please note that the `BioExtremeEvent` project is released with a
[Contributor Code of
Conduct](https://contributor-covenant.org/version/2/1/CODE_OF_CONDUCT.html).
By contributing to this project, you agree to abide by its terms.

## Acknowledgments

We thank everyone who has helped to improve this package through their
user feedback.

## References

The dataset used in the exemple comes from : Embury, O., Merchant, C.J.,
Good, S.A., Rayner, N.A., Høyer, J.L., Atkinson, C., Block, T.,
Alerskans, E., Pearson, K.J., Worsfold, M., McCarroll, N., Donlon, C.,
(2024). Satellite-based time-series of sea-surface temperature since
1980 for climate applications. Sci Data 11, 326. doi:
<https://doi.org/10.1038/s41597-024-03147-w>
