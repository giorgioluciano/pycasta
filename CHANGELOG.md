# Changelog

## 2.0.0

- New package `pycasta` with the commands `run`, `batch` and `measures`.
- The exact weighted alpha complex comes from the external backend `pocketlab`
  (CGAL); `run` and `batch` exit with a clear message when it is missing.
- Reference datasets are no longer shipped: benchmark scripts live in `benchmarks/`
  and the data will be linked from the article.
- Legacy code (GUI, ranking, conservation, old experiments) was removed from this
  branch and is kept in the `pycasta-legacy` repository.