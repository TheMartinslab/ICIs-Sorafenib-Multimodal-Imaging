# FlowCore Time-parameter fix script
# Fixes time jumps caused by appended acquisition

library(flowCore)

# ===================  Settings  ===================
# Enter the FCS file name to fix here (no path needed)
input_filename <- "sample.fcs"  # e.g. "sample001.fcs"

# Input and output folders
input_folder <- ""    # Set the input folder, e.g. "F:/your/path/Unmixed/"
output_folder <- ""   # Set the output folder, e.g. "F:/your/path/Time_fixed"

# Time-fix parameter
sampling_interval <- 0.01  # Sampling interval (seconds)
# ===================================================

# Stop early if paths are not set
if (input_folder == "" || output_folder == "") {
  stop("Please set input_folder and output_folder first!")
}

# Build full paths
input_path <- paste0(input_folder, input_filename)
output_filename <- paste0("fixed_", input_filename)
output_path <- paste0(output_folder, output_filename)

# Create output folder if it does not exist
if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
}

cat("Processing file:", input_filename, "\n")

# Read FCS file
fcs_data <- read.FCS(input_path)

# Get expression matrix
expr_matrix <- exprs(fcs_data)

# Check Time parameter
if (!"Time" %in% colnames(expr_matrix)) {
  stop("Error: Time parameter not found!")
}

# Show the original Time range
cat("Original Time range:", range(expr_matrix[, "Time"]), "\n")

# Detect jump points
time_values <- expr_matrix[, "Time"]
time_diff <- diff(time_values)
jump_points <- which(time_diff < -1)  # Points where time goes backwards

cat("Detected", length(jump_points), "time jump point(s)\n")

# Fix the time parameter
if (length(jump_points) > 0) {
  # Option B: fix jump points while preserving relative time relationships
  fixed_time <- time_values

  for (i in seq_along(jump_points)) {
    jump_idx <- jump_points[i] + 1

    # Compute the offset to add
    prev_time <- fixed_time[jump_idx - 1]
    current_time <- time_values[jump_idx]
    offset <- prev_time + sampling_interval - current_time

    # From the jump point onward, add the offset to all subsequent times
    end_idx <- ifelse(i < length(jump_points), jump_points[i + 1], length(fixed_time))
    fixed_time[jump_idx:end_idx] <- time_values[jump_idx:end_idx] + offset

    cat("Fixed jump point", i, ": index", jump_idx, ", offset added:", round(offset, 3), "\n")
  }
} else {
  # If there are no jumps, just use a uniform time series
  cat("No jump points detected; generating a uniform time series\n")
  fixed_time <- seq(0, by = sampling_interval, length.out = nrow(expr_matrix))
}

# Replace the Time parameter
expr_matrix[, "Time"] <- fixed_time

cat("Fixed Time range:", range(fixed_time), "\n")

# Rebuild the flowFrame
fixed_fcs <- flowFrame(
  exprs = expr_matrix,
  parameters = parameters(fcs_data),
  description = description(fcs_data)
)

# Save the fixed file
write.FCS(fixed_fcs, output_path)

cat("File fix complete!\n")
cat("Output file:", output_path, "\n")

# Simple verification
cat("\n=== Fix verification ===\n")
cat("Total events:", nrow(expr_matrix), "\n")
cat("Time monotonicity check: ", ifelse(all(diff(fixed_time) >= 0), "passed", "still has issues"), "\n")