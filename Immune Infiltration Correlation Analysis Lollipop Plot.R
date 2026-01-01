# =============================================================================
# Step 0: Basic Settings and Path Configuration
# =============================================================================
# Define data file name (make sure the file name and path are correct)
input_filename <- "CTSG_correlation_results.csv"  # Input data file
# Set working directory, make sure to change it to the actual path
working_dir <- "I:\\2025 Tutorials New\\11.7.5, Bioinformatics and Machine Learning to Identify Key Diagnostic Genes\\32.Key Genes and Immune Infiltration Cells Lollipop Plot"
setwd(working_dir)  # Set the current working directory

# =============================================================================
# Step 1: File Existence Check and Data Reading
# =============================================================================
if (!file.exists(input_filename)) {  # If the file does not exist, stop and report error
  stop("Data file does not exist, please check the file path and name!")  # Error message
} else {
  cat("Step 1: Data file exists, starting to read data...\n")  # Output information
}

# Read the CSV file and retain original column names
raw_data <- read.table(input_filename, header = TRUE, sep = ",", check.names = FALSE)  # Read data
# Output completion information
cat("Step 1: Data reading completed, the file contains", nrow(raw_data), "rows of data.\n")

# =============================================================================
# Step 2: Define Helper Functions
# =============================================================================
# Define a function to return color based on p-value, using a more vibrant color palette
color_palette <- c("#ff6f69", "#ffcc5c", "#88d8b0", "#6b5b95", "#355c7d")  # Define color vector

# Function: Return the corresponding color based on value x (x represents p-value)
getColorByPValue <- function(x, palette) {  # Define function with parameters x and color palette
  chosen_color <- ifelse(x > 0.8, palette[1],  # If x is greater than 0.8, return the first color
                         ifelse(x > 0.6, palette[2],  # Otherwise, if x is greater than 0.6, return the second color
                                ifelse(x > 0.4, palette[3],  # Otherwise, if x is greater than 0.4, return the third color
                                       ifelse(x > 0.2, palette[4],  # Otherwise, if x is greater than 0.2, return the fourth color
                                              palette[5]))))  # In other cases, return the fifth color
  return(chosen_color)  # Return the chosen color
}

# Define a function to return point size based on correlation coefficient absolute value
# Define 5 different point sizes
size_values <- seq(2.5, 5.5, length.out = 5)  # Define point sizes in levels
getPointSizeByR <- function(val) {  # Define function with parameter correlation coefficient
  abs_val <- abs(val)  # Calculate absolute value
  point_size <- ifelse(abs_val < 0.1, size_values[1],  # If the absolute value is less than 0.1, use the first size
                       ifelse(abs_val < 0.2, size_values[2],  # Otherwise, if less than 0.2, use the second size
                              ifelse(abs_val < 0.3, size_values[3],  # Otherwise, if less than 0.3, use the third size
                                     ifelse(abs_val < 0.4, size_values[4],  # Otherwise, if less than 0.4, use the fourth size
                                            size_values[5]))))  # Otherwise, use the fifth size
  return(point_size)  # Return point size
}

# =============================================================================
# Step 3: Data Processing and Calculation
# =============================================================================
cat("Step 3: Starting data processing...\n")  # Output information
# To prevent variable name conflicts, copy the raw data to a new variable
plot_data <- raw_data  

# Check if the data contains the required columns (env, r, p)
required_cols <- c("env", "r", "p")  # Define required column names
for (col in required_cols) {  # Loop to check each required column
  if (!col %in% colnames(plot_data)) {  # If a column is missing, report error
    stop(paste("The required column is missing from the data:", col))
  }
}

# Calculate color for each data point (based on p-value) and store in a new variable
plot_data$colorAssigned <- getColorByPValue(plot_data$p, color_palette)  # Calculate color
# Calculate point size for each data point (based on correlation coefficient r) and store in a new variable
plot_data$pointSize <- getPointSizeByR(plot_data$r)  # Calculate point size

# To make the plot more aesthetic, sort the data by correlation coefficient from smallest to largest
plot_data <- plot_data[order(plot_data$r), ]  # Sort the data

# Create a progress bar to represent the percentage of data processing completion (just an example, redundant code)
pb <- txtProgressBar(min = 0, max = 100, style = 3)  # Create progress bar
for (i in 1:100) {  # Simulate processing progress
  Sys.sleep(0.005)  # Pause for 5 milliseconds
  setTxtProgressBar(pb, i)  # Update progress bar
}
close(pb)  # Close progress bar
cat("Step 3: Data processing completed.\n")  # Output completion message

# =============================================================================
# Step 4: Plotting Setup and Graph Generation
# =============================================================================
cat("Step 4: Starting to plot...\n")  # Output information
# Calculate X-axis range, rounding the maximum correlation coefficient absolute value to the nearest decimal
x_axis_limit <- ceiling(max(abs(plot_data$r)) * 10) / 10  # Calculate maximum X-axis value

# Open PDF device to output the graph file
pdf(file = "Modified_ELANE_Correlation_Plot.pdf", width = 9.5, height = 7)  # Open PDF device

# Define plot layout: main plot and two legends
layout_matrix <- matrix(c(1,1,1,1,1,0,2,0,3,0), ncol = 2)  # Define layout matrix
layout(widths = c(8, 2.2), heights = c(1, 2, 1, 2, 1), mat = layout_matrix)  # Set layout

# Set overall plot parameters, keeping white background, no extra background color
par(family = "sans", bg = "white", las = 1, mar = c(5, 18, 4, 4), cex.axis = 1.5, cex.lab = 2)

# =============================================================================
# Step 4.1: Draw Main Plot Area
# =============================================================================
# Create an empty plot area for subsequent graphic elements
plot(1, type = "n",                      # Do not show data points
     xlim = c(-x_axis_limit, x_axis_limit),  # Set X-axis range
     ylim = c(0.5, nrow(plot_data) + 0.5),     # Set Y-axis range
     xlab = "Correlation Coefficient",       # X-axis label
     ylab = "",                                # Y-axis label empty
     yaxt = "n",                               # Do not show Y-axis ticks
     yaxs = "i",                               # Fixed axis style
     axes = FALSE)                             # Do not automatically draw axes

# Add English title to the top of the plot
title(main = "Correlation between Gene and Immune Cells", cex.main = 2, col.main = "grey20")  # Plot title

# Add gridlines (no background color, only grid), using light gray dotted lines
grid(nx = NA, ny = nrow(plot_data), col = "grey85", lty = "dotted", lwd = 1.5)  # Draw grid

# Draw "lollipop" lines, from the origin (0) to each data point's correlation coefficient position
segments(x0 = plot_data$r,               # Starting X coordinate as correlation coefficient
         y0 = 1:nrow(plot_data),         # Starting Y coordinate as row number of data
         x1 = 0,                         # Ending X coordinate at 0
         y1 = 1:nrow(plot_data),         # Ending Y coordinate same as starting
         lwd = 5,                        # Line width set to 5
         col = adjustcolor("grey20", alpha.f = 0.7))  # Line color as semi-transparent gray

# Plot each data point, using the calculated color and size
points(x = plot_data$r,                 # Data point X coordinate
       y = 1:nrow(plot_data),           # Data point Y coordinate
       col = plot_data$colorAssigned,   # Use custom color
       pch = 16,                        # Use solid circle point
       cex = plot_data$pointSize)       # Point size determined by correlation coefficient

# Add cell type names (from "env" column) to the left, slightly offset to the left
text(x = par("usr")[1] - 0.02 * x_axis_limit,  # X coordinate slightly smaller than current X-axis min
     y = 1:nrow(plot_data),                   # Y coordinate corresponds to each data point
     labels = plot_data$env,                  # Use cell type names
     adj = 1,                                 # Left alignment
     xpd = TRUE,                              # Allow text to exceed plot area
     cex = 1.5,                               # Text size
     col = "grey10")                          # Text color

# Add p-value text on the right, display "<0.001" if p-value is smaller than 0.001
p_text <- ifelse(plot_data$p < 0.001, "<0.001", sprintf("%.03f", plot_data$p))  # Format p-value text
# Set p-value threshold
p_threshold <- 0.05  
text(x = par("usr")[2] + 0.02 * x_axis_limit,  # X coordinate slightly larger than current X-axis max
     y = 1:nrow(plot_data),                   # Y coordinate corresponds to each data point
     labels = p_text,                         # Display p-value text
     adj = 0,                                 # Right alignment
     xpd = TRUE,                              # Allow text to exceed plot area
     col = ifelse(plot_data$p < p_threshold, "red", "black"),  # Display red if p-value is smaller than threshold
     cex = 1.5)                              # Text size

# Add X-axis (only display values, no ticks)
axis(side = 1, tick = FALSE, col.axis = "grey20", cex.axis = 1.5)  # Draw X-axis

# =============================================================================
# Step 4.2: Draw Left Legend —— Point Size Explanation
# =============================================================================
# Set legend plot area parameters
par(mar = c(0, 4, 3, 4))  # Adjust margins
plot(1, type = "n", axes = FALSE, xlab = "", ylab = "")  # Empty plot area
# Draw legend, showing different abs(r) point sizes
legend("left",
       legend = c(0.1, 0.2, 0.3, 0.4, 0.5),  # Legend labels
       col = "black",                        # Label color
       pt.cex = size_values,                 # Use predefined point sizes
       pch = 16,                             # Solid circle points
       bty = "n",                            # No border
       cex = 2,                              # Text size
       title = "abs(r)",                     # Legend title
       text.col = "grey10",                  # Legend text color
       title.col = "grey10",                 # Legend title color
       border = NA)                          # No border

# =============================================================================
# Step 4.3: Draw Right Legend —— Point Color Explanation
# =============================================================================
par(mar = c(0, 6, 4, 6), cex.axis = 1.5, cex.main = 2)  # Set right legend area margins and font size
# Use bar plot to display the color intervals corresponding to p-values
barplot(rep(1, 5),                      # Create 5 bars, each with value 1
        horiz = TRUE,                   # Horizontal bar plot
        space = 0,                      # No space between bars
        border = NA,                    # No border
        col = color_palette,            # Use custom color palette
        xaxt = "n",                     # Do not show X-axis
        yaxt = "n",                     # Do not show Y-axis
        xlab = "",                      # Empty X-axis label
        ylab = "",                      # Empty Y-axis label
        main = "p value",               # Legend title
        col.main = "grey10",            # Title color
        font.main = 2)                  # Title font bold
# Add right axis labels, displaying corresponding p-value intervals
axis(side = 4, at = 0:5, labels = c(1, 0.8, 0.6, 0.4, 0.2, 0), tick = FALSE, col.axis = "grey20")

# =============================================================================
# Step 5: Complete Plotting and Close Device
# =============================================================================
dev.off()  # Close the PDF device, output final graph file
cat("Step 5: Plotting completed, PDF file has been generated.\n")  # Output completion message
