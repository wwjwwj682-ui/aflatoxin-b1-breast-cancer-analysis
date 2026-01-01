# --- Load necessary packages ---
library(ggvenn)
library(gridExtra)
library(ggplot2)
library(eulerr)

# --- Set working directory ---
setwd("D:\\BaiduNetdiskDownload\\Nettoxin+MachineLearning+MolecularDocking\\Data\\06. Target Gene Set from ChEMBL, Pharmmapper, and Swiss Target Prediction")

# --- Create output folder ---
outputDir <- "output_folder"
if (!dir.exists(outputDir)) dir.create(outputDir)

# --- Get all txt files (excluding compound.txt) ---
files <- list.files(pattern="\\.txt$")
files <- files[files != "compound.txt"]

# --- Read gene information from all txt files and organize into geneList ---
geneList <- list()
for (inputFile in files) {
  rt <- read.table(inputFile, header=FALSE, sep="\t", check.names=FALSE, stringsAsFactors=FALSE)
  geneNames <- unlist(strsplit(as.vector(rt[,1]), " "))
  geneNames <- trimws(geneNames)         # Remove leading and trailing spaces
  geneNames <- geneNames[geneNames != ""]# Remove empty strings
  uniqGene <- unique(geneNames)
  setName <- tools::file_path_sans_ext(basename(inputFile))  # Use file name without extension as set name
  geneList[[setName]] <- uniqGene
}

# --- Calculate the union of all gene names ---
unionGenes <- Reduce(union, geneList)
unionCount <- length(unionGenes)

# --- Create Venn diagram and save ---
pdf(file = file.path(outputDir, "venn.pdf"), width = 6, height = 6)
venn_plot <- ggvenn(
  geneList,
  show_percentage = TRUE,
  stroke_color = "white",
  stroke_size = 0.5,
  fill_color = c("#FFA700", "#1E90FF", "#4DAF4A", "#984EA3", "#FF7F00")[seq_along(geneList)], # Adjust for multiple sets
  set_name_color = c("#FFA700", "#1E90FF", "#4DAF4A", "#984EA3", "#FF7F00")[seq_along(geneList)],
  set_name_size = 6,
  text_size = 4.5
)
# Add union gene count
grid.arrange(venn_plot, textGrob(paste("Union Gene Count:", unionCount), gp=gpar(fontsize=14)), ncol=1, heights=c(5, 1))
dev.off()

# --- Output union genes to output_folder ---
write.table(unionGenes, file = file.path(outputDir, "Compound_gene.txt"),
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)

setSizes <- sapply(geneList, length)
pdf(file = file.path(outputDir, "set_barplot.pdf"), width=6, height=4)
ggplot(data.frame(Set=names(setSizes), Size=setSizes), aes(x=Set, y=Size, fill=Set)) +
  geom_bar(stat="identity") +
  theme_minimal() + ylab("Gene Count") + xlab("") +
  theme(axis.text.x = element_text(angle=45, hjust=1))
dev.off()

# geneList is already a list, where each set name corresponds to a vector of gene names
fit <- euler(geneList)

outputDir <- "output_folder"  # Confirm the output directory
pdf(file = file.path(outputDir, "euler.pdf"), width = 6, height = 6)
plot(fit, fills = list(fill = c("#FFA700", "#1E90FF", "#4DAF4A", "#984EA3")[seq_along(geneList)], alpha = 0.7),
     labels = list(font = 2), edges = list(lwd = 2), quantities = TRUE)
dev.off()

library(ggplot2)

setSize <- sapply(geneList, length)
commonGenes <- Reduce(intersect, geneList)
nCommon <- length(commonGenes)
df <- data.frame(
  group = names(setSize),
  value = setSize - nCommon
)
df <- rbind(df, data.frame(group = "Common", value = nCommon))

# Save as PDF
pdf("output_folder/flower_plot.pdf", width=6, height=6) # Specify save path and size

print(
  ggplot(df, aes(x = group, y = value, fill = group)) +
    geom_bar(stat = "identity", width=1) +
    coord_polar(start = 0) +
    theme_minimal() +
    labs(title = "Petal Diagram (Flower Plot)", y = "Gene Count", x = "")
)

dev.off()

cat("Processing complete! Venn diagram and union gene list have been output.\n")
