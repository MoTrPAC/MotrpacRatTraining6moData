# Contributing to MotrpacRatTraining6moData

## Set up your computer (once)

The help pages link to functions in other packages, such as
[`FELLA::enrich()`](https://rdrr.io/pkg/FELLA/man/enrich-funs.html). To
write those links, roxygen2 looks inside each linked package, so every
package listed in `DESCRIPTION` must be installed, including the ones
under `Suggests`. Several of them come from Bioconductor or GitHub.
Start R in the package folder and run:

``` r

install.packages("pak")  # skip if pak is already installed
pak::local_install_dev_deps(upgrade = FALSE)
```

`upgrade = FALSE` installs only the packages you are missing. Without
it, pak also upgrades every package you already have.

Use the roxygen2 version recorded in the `Config/roxygen2/version` field
of `DESCRIPTION`, or a newer one. Check yours with
`packageVersion("roxygen2")` and update it with
`pak::pkg_install("roxygen2")`. If you document with a newer roxygen2,
it updates that field and may change many help files; commit those
changes in a separate commit.

## Change the documentation

The help files in `man/` are generated, so do not edit them by hand.
Edit the roxygen comments in `R/data.R`, then run:

``` r

devtools::document()
```

Before committing, review the changes in `man/` with `git diff man/`.
Each change there should come from something you changed in `R/`. If
other help files changed, your computer is probably missing a package or
has a different roxygen2 version.

## Check the package

Before opening a pull request, run:

``` r

devtools::check()
```

GitHub Actions runs the same check on every pull request.
