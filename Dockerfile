FROM satijalab/seurat:6.0.1
# For nf pipeline, install packages not in satija lab image
RUN Rscript -e 'install.packages("BiocManager", repos = "https://cloud.r-project.org"); BiocManager::install(c("tidyverse", "openxlsx", "scCustomize", "scDblFinder"), update = FALSE, ask=FALSE)'
