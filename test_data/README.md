# Test data for the MAVISp Python package

This directory collects a small dataset to test the MAVISp Python package,
including the TP53 protein for both ensemble and simple mode.

In order to run the example, please follow the instructions in the README.md
file in the main folder of this repository

The CLI and web examples include three interactomes:

- **DDX10** retains two rows for accession `Q5JQF8` and reports a warning.
- **TP53** uses synthetic scores to exercise populated and blank source scores.
- **TP53-2** uses `P04637_aggregated.csv` to demonstrate base-entry data for an
  isoform. Its input also contains an unnamed structural partner that the
  exporter skips with a warning.

DDX10 and TP53-2 have small simple-mode mutation lists for the example.
