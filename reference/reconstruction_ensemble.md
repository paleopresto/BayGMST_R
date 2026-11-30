# Extract posterior ensemble members of the reconstruction

Returns individual posterior draws of the temperature series, one column
per ensemble member, for analyses that need more than the summary bands
of
[`reconstruct()`](https://paleopresto.github.io/BayGMST_R/reference/reconstruct.md)
(e.g. propagating uncertainty into trends, extremes, or comparisons with
other reconstructions). Members are evenly thinned from all post-warmup
draws, so each column is one coherent draw of the whole series.

## Usage

``` r
reconstruction_ensemble(
  fit,
  n_members = 1000,
  instrumental = c("proxy_only", "observed")
)
```

## Arguments

- fit:

  A `"baygmst_fit"` object, as returned by
  [`fit_baygmst()`](https://paleopresto.github.io/BayGMST_R/reference/fit_baygmst.md).

- n_members:

  Number of ensemble members to return. It cannot exceed the number of
  post-warmup draws in the fit (`chains * iter_sampling` in
  [`fit_baygmst()`](https://paleopresto.github.io/BayGMST_R/reference/fit_baygmst.md);
  6000 with the defaults), so for a larger ensemble, e.g. 10000 members,
  fit with more draws (e.g. `chains = 4, iter_sampling = 2500`). `NULL`
  returns all draws.

- instrumental:

  What to use for the instrumental years: `"proxy_only"` (default) or
  `"observed"`. See Details.

## Value

A `data.frame` with one row per year in `fit$years` and columns

- year:

  Calendar year.

- type:

  `"reconstruction"` or `"instrumental"`.

- T_obs:

  Observed instrumental temperature (`NA` for reconstructed years).

- m0001, m0002, ...:

  One column per ensemble member.

The draw indices used are stored in `attr(x, "draws")`. Save it
yourself, e.g.
`write.csv(x, gzfile("gmst_ensemble.csv.gz"), row.names = FALSE)`.

## Details

For the reconstructed (pre-instrumental) years each member is a draw of
the latent temperature `y_mis`. For the instrumental years,
`instrumental` chooses what goes in:

- `"proxy_only"`:

  (default) draws of `y_ins_fitted`, the estimate of the instrumental
  years from the proxies alone (the quantity whose bands
  [`reconstruct()`](https://paleopresto.github.io/BayGMST_R/reference/reconstruct.md)
  reports for those years). Use this to compare the proxy-based estimate
  with the instrumental record.

- `"observed"`:

  the instrumental values themselves, identical in every member. Because
  the model treats instrumental temperature as error-free, this is the
  posterior of the temperature in those years; use it for a continuous
  GMST ensemble spanning the whole period.

## See also

[`reconstruct()`](https://paleopresto.github.io/BayGMST_R/reference/reconstruct.md)
for summary bands.
