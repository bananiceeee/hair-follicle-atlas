# Replot only metagene diagnostic panels 11-16 from existing tables.
path <- "D:/Desktop/water/AROH_thesis_archive/code/05_plotting/01_plot_bulk_programs.R"
lines <- readLines(path, encoding = "UTF-8")
input_start <- grep("^#### 01[.]program_define read input tables", lines)
qc_start <- grep("^# Compact QC layouts", lines)
stopifnot(length(input_start) == 1L, length(qc_start) == 1L)
source(textConnection(c(lines[seq_len(input_start - 1L)], lines[qc_start:length(lines)])),
  encoding = "UTF-8")
