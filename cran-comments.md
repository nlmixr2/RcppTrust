### R CMD check results

0 errors | 0 warnings | 0 notes

* This release fixes the 'valgrindExtra' additional issue: a test that relied
  on floating-point rounding at huge magnitudes (NEWUOA's `ierr = 3` exit)
  gave a different result under valgrind. It is now skipped on CRAN.

* It also removes the valgrind "possibly lost" report from libgomp thread
  creation: the OpenMP stress tests (test-only code) are now skipped on CRAN.
